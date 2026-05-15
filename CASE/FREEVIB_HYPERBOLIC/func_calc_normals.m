function geom = func_calc_normals(FEM, geom)
% FUNC_CALC_NORMALS Generates nodal normal vectors efficiently
%
% Inputs:
%   geom        : Structure containing geom.xyz and geom.conn
%   normal_type : 'element', 'average', or 'adaptive' (Default: 'adaptive')
%   angle_tol   : Crease angle threshold in degrees (Optional, default = 25)
%
% Outputs:
%   geom.normal : [N_elems x 4 x 3] The chosen normal vector field
% -------------------------------------------------------------------------

    if nargin < 3
        FEM.angle_tol = 25;
    end
    if nargin < 2
        FEM.normal_type = 'adaptive'; % The safest default for shells
    end

    angle_tol = FEM.angle_tol;
    normal_type = FEM.normal_type;
    

    xyz = geom.xyz;
    conn = geom.conn;
    num_elems = size(conn, 1);
    % num_nodes = size(xyz, 1);
    num_conn = size(conn,2);

    %% 1. RAW INGREDIENT: Element Normal Calculation
    % We calculate this as a temporary variable, because the other methods need it.
    s_c = [-1; 1; 1; -1];
    t_c = [-1; -1; 1; 1];
    [~, dN_ds, dN_dt] = func_shape(s_c, t_c);
    
    normal_ele = zeros(num_elems, 4, 3);
    for ii = 1: num_elems
        xp = xyz(conn(ii,:), :);
        [~, ~, n_vec, ~] = func_basloc(dN_ds, dN_dt, xp);
        normal_ele(ii, :, :) = n_vec;
    end

    %% 2. DECISION SWITCH: Calculate only the requested normal
    geom.normal = zeros(num_elems, 4, 3); % Preallocate final output

    switch lower(normal_type)
        
        case 'real'
            % Exact analytical normals (Calculated mathematically by the mesher)
            % It assumes the mesher saved them as geom.n_ril
            if isfield(geom, 'normal_ril')
                geom.normal = geom.normal_ril;
            else
                error('Normal type ''ril'' selected, but geom.normal_ril is missing. Check your mesher.');
            end

        case 'element'
            % Fastest method. Just use the raw flat normals.
            geom.normal = normal_ele;

        case 'average'
            % Smooth nodal average (Good for continuous curved shells)
            for ii = 1:num_elems
                for jj = 1:num_conn
                    idx = conn(ii, jj);
                    [row, col] = find(conn == idx);
                    n_avg_sum = zeros(1, 3);
                    for kk = 1:length(row)
                        n_import = reshape(normal_ele(row(kk), col(kk), :), 1, 3);
                        n_avg_sum = n_avg_sum + n_import;
                    end
                    geom.normal(ii,jj,:) = n_avg_sum ./ norm(n_avg_sum);
                end
            end

        case 'adaptive'
            % Crease-aware adaptive normal (Best for folded structures)
            cos_tol = cosd(angle_tol);
            for ii = 1:num_elems
                for jj = 1:num_conn
                    idx = conn(ii, jj);
                    n_idx = reshape(normal_ele(ii, jj, :), 1, 3);
                    [row, col] = find(conn == idx);
                    n_adapt_sum = zeros(1, 3);
                    for kk = 1:length(row)
                        n_import = reshape(normal_ele(row(kk), col(kk), :), 1, 3);
                        if dot(n_idx, n_import) > cos_tol 
                            n_adapt_sum = n_adapt_sum + n_import;
                        end
                    end
                    geom.normal(ii,jj,:) = n_adapt_sum ./ norm(n_adapt_sum);
                end
            end
            
        otherwise
            error('Invalid normal_type. Choose ''real'', ''element'', ''average'', or ''adaptive''.');
    end

end


function [N, dN_ds, dN_dt] = func_shape(s, t)
% FUNC_SHAPE Calculates Bilinear Shape Functions
% Inputs: s, t (Natural coordinates)
% Outputs:
%   N     : [1x4] Shape function values
%   dN_ds : [1x4] Derivative w.r.t s
%   dN_dt : [1x4] Derivative w.r.t t
s = s(:);
t = t(:);
N = 0.25 .* [(1-s).*(1-t), (1+s).*(1-t), (1+s).*(1+t), (1-s).*(1+t)];
dN_ds = 0.25 .* [-(1-t),  (1-t), (1+t), -(1+t)];
dN_dt = 0.25 .* [-(1-s), -(1+s), (1+s),  (1-s)];
end

function [a1, a2, n_vec, dA] = func_basloc(dN_ds, dN_dt, xp)
% FUNC_BASLOC Computes Local Covariant Basis at Integration Points
% Inputs:
%   dN_ds, dN_dt : Shape function derivatives
%   xp           : Nodal coordinates
% Outputs:
%   a1, a2 : [4x3] Covariant base vectors (tangent to surface)
%   n_vec  : [4x3] Unit normal vectors
%   dA     : [4x1] Area Jacobian (Magnitude of cross product)
a1 = (dN_ds * xp); 
a2 = (dN_dt * xp); 
n_raw = cross(a1, a2, 2);  
dA = vecnorm(n_raw, 2, 2); 
n_vec = n_raw ./ dA; 

% [SAFETY CHECK]
if any(dA < 1e-12)
    error('Element Jacobian is zero or negative. Check mesh for collapsed or inverted elements.');
end
end

