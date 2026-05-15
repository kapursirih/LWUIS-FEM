function Fe = el__F(xyz, f_body, ~)
% EL_SHELL_F Universal Body Force Calculation
% Support: T3 (Triangle), Q4 (Linear Quad), T6 (Quadratic Tri), Q8 (Quadratic Quad)
%
% Inputs:
%   xyz    : [N_node x 3] Coordinates
%   f_body : [n_dof x 1] Force vector (N/m^2 or Volume Load depending on input)
%   ~      : (Ignored 3rd arg)
    % 1. Setup & Dynamic Sizing
    [n_node, ~] = size(xyz);
    n_dof       = numel(f_body);
    
    % Ensure column vector
    f_body = f_body(:);
    
    % Return early if zero load
    if all(f_body == 0)
        Fe = zeros(n_node * n_dof, 1);
        return; 
    end
    % 2. Get Integration Rule
    [gs, weights] = get_integration_rule(n_node);
    % 3. Fast Integration Loop
    % Pre-allocate matrix [Rows=DOFs, Cols=Nodes]
    fn_matrix = zeros(n_dof, n_node);
    for i = 1:size(gs, 1)
        s = gs(i,1); 
        t = gs(i,2);
        w = weights(i);
        % A. Geometry (Shape Functions & Jacobian)
        [N, detJ] = get_geom_math(n_node, xyz, s, t);
        % B. Fast Accumulation
        % Formula: Force = Load * detJ * weight * N
        % [n_dof x 1] * [1 x n_node] -> [n_dof x n_node] matrix  
        fn_matrix = fn_matrix + (f_body * N) * detJ * w;
    end
    
    % 4. Flatten to Standard Vector
    Fe = fn_matrix(:);
end
%==========================================================================
% HELPER 1: Select Integration Rule (Gauss Points)
%==========================================================================
function [gs, weights] = get_integration_rule(n_node)
    switch n_node
        case 3 % TRIANGLE (T3) - 1 Point Rule
            gs = [1/3, 1/3];
            weights = 0.5; 
            
        case 4 % QUADRILATERAL (Q4) - 2x2 Gauss Rule
            r = 0.577350269189626; % 1/sqrt(3)
            % CORRECTION APPLIED HERE:
            gs = [-r, -r;  r, -r;  r,  r; -r,  r];
            weights = [1; 1; 1; 1]; 
            
        case 6 % TRIANGLE (T6) - 3 Point Rule
            gs = [1/6, 1/6; 2/3, 1/6; 1/6, 2/3];
            weights = [1/6; 1/6; 1/6]; 
            
        case 8 % QUADRILATERAL (Q8) - 3x3 Gauss Rule
            r = 0.774596669241483; % sqrt(0.6)
            p = [-r, 0, r];
            w = [5/9, 8/9, 5/9];
            
            [S, T] = meshgrid(p, p);
            gs = [S(:), T(:)];
            
            [Ws, Wt] = meshgrid(w, w);
            weights = Ws(:) .* Wt(:);
            
        otherwise
            error('Unsupported element node count: %d', n_node);
    end
end
%==========================================================================
% HELPER 2: Shape Functions & Jacobian Logic
%==========================================================================
function [N, detJ] = get_geom_math(n_node, xyz, s, t)
    
    switch n_node
        % -----------------------------------------------------------------
        case 3 % TRIANGLE (Linear T3)
        % -----------------------------------------------------------------
            N = [(1-s-t), s, t];
            dN_ds = [-1; 1; 0];
            dN_dt = [-1; 0; 1];
            
        % -----------------------------------------------------------------
        case 4 % QUADRILATERAL (Bilinear Q4)
        % -----------------------------------------------------------------
            N = 0.25 * [(1-s)*(1-t), (1+s)*(1-t), (1+s)*(1+t), (1-s)*(1+t)];
            dN_ds = 0.25 * [-(1-t);  (1-t); (1+t); -(1+t)];
            dN_dt = 0.25 * [-(1-s); -(1+s); (1+s);  (1-s)];
            
        % -----------------------------------------------------------------
        case 6 % TRIANGLE (Quadratic T6)
        % -----------------------------------------------------------------
            L1 = 1-s-t; L2=s; L3=t;
            % Shape Functions
            N = [ L1*(2*L1-1), L2*(2*L2-1), L3*(2*L3-1), ...
                  4*L1*L2,     4*L2*L3,     4*L3*L1 ];
            
            % Derivatives
            dN_ds = [ 1-4*L1;   4*L2-1;   0;        4*(L1-L2);  4*L3; -4*L3 ];
            dN_dt = [ 1-4*L1;   0;        4*L3-1;  -4*L2;       4*L2;  4*(L1-L3)];
            
        % -----------------------------------------------------------------
        case 8 % QUADRILATERAL (Quadratic Q8 Serendipity)
        % -----------------------------------------------------------------
            % Node Order: 
            % 1:(-1,-1), 2:(1,-1), 3:(1,1), 4:(-1,1) [Corners]
            % 5:(0,-1), 6:(1,0), 7:(0,1), 8:(-1,0)   [Midsides]
            
            % Shape Functions
            N = zeros(1,8);
            % Corners
            N(1) = 0.25*(1-s)*(1-t)*(-s-t-1);
            N(2) = 0.25*(1+s)*(1-t)*( s-t-1);
            N(3) = 0.25*(1+s)*(1+t)*( s+t-1);
            N(4) = 0.25*(1-s)*(1+t)*(-s+t-1);
            % Midsides
            N(5) = 0.5*(1-s^2)*(1-t); % Bottom
            N(6) = 0.5*(1+s)*(1-t^2); % Right
            N(7) = 0.5*(1-s^2)*(1+t); % Top
            N(8) = 0.5*(1-s)*(1-t^2); % Left
            
            % Derivatives dN/ds
            dN_ds = zeros(8,1);
            dN_ds(1) = 0.25*(1-t)*(2*s+t);
            dN_ds(2) = 0.25*(1-t)*(2*s-t);
            dN_ds(3) = 0.25*(1+t)*(2*s+t);
            dN_ds(4) = 0.25*(1+t)*(2*s-t);
            dN_ds(5) = -s*(1-t);
            dN_ds(6) = 0.5*(1-t^2);
            dN_ds(7) = -s*(1+t);
            dN_ds(8) = -0.5*(1-t^2);
            
            % Derivatives dN/dt
            dN_dt = zeros(8,1);
            dN_dt(1) = 0.25*(1-s)*(s+2*t);
            dN_dt(2) = 0.25*(1+s)*(-s+2*t);
            dN_dt(3) = 0.25*(1+s)*(s+2*t);
            dN_dt(4) = 0.25*(1-s)*(-s+2*t);
            dN_dt(5) = -0.5*(1-s^2);
            dN_dt(6) = -t*(1+s);
            dN_dt(7) = 0.5*(1-s^2);
            dN_dt(8) = -t*(1-s);
    end
    % ---------------------------------------------------------------------
    % JACOBIAN CALCULATION
    % ---------------------------------------------------------------------
    a1 = dN_ds.' * xyz; 
    a2 = dN_dt.' * xyz;
    detJ = norm(cross(a1, a2));
end
