function [stress_e, strain_e] = el__S(xp, up, prop, normal_p, misc)
% DKMQ24_K Stiffness Matrix Calculation
%
% Consistency Update:
% Helper function arguments now strictly match main function variable names.


% 1. UNPACK VARIABLES
% -------------------------------------------------------------------------
Hm = prop.Hm; % [3x3]
Hb = prop.Hb; % [3x3]
Hs = prop.Hs; % [2x2]
Hmb = prop.Hmb;

t_method = misc.t_method;
t_option = misc.t_option;

% 2. CORNER GEOMETRY (Nodal Normals & Rotations)
% -------------------------------------------------------------------------
if isempty(normal_p)     
    % CASE: 'elem' (Calculate normals strictly from element geometry)
    xi_c = [-1;  1;  1; -1];     % Natural coordinates of the 4 corner nodes
    et_c = [-1; -1;  1;  1];
    
    % Calculate derivatives at corners to find normal vectors
    [~, dN_ds, dN_dt] = func_shape(xi_c, et_c);
    [~, ~, normal_p, ~] = func_basloc(dN_ds, dN_dt, xp);
end

% Construct Rotation Tensors at Nodes
% RNi: [3x3x4] Rotation matrices transforming Global -> Local Nodal System
% Used to ensure the drilling DOF is aligned with the node's normal.
RNi = zeros(3, 3, 4);
for idx = 1:4
    nx = normal_p(idx,1);
    ny = normal_p(idx,2);
    nz = normal_p(idx,3);
    
    % Skew-symmetric-like construction for rotation alignment
    RNi(:,:,idx) = [ 0,  nz, -ny;
                    -nz,  0,  nx;
                     ny, -nx,  0];
end

% 3. EDGE GEOMETRY (Topology & Shear Constraints)
% -------------------------------------------------------------------------
idx_i = [1, 2, 3, 4];     % Start node indices for edges
idx_j = [2, 3, 4, 1];     % End node indices for edges

% Edge vectors and lengths
x_vec  = xp(idx_j,:) - xp(idx_i,:);     % [4x3] Vector along each edge
Lk     = vecnorm(x_vec, 2, 2);          % [4x1] Length of each edge
tsk    = (x_vec ./ Lk);                 % [4x3] Unit tangent vectors along edges

% Mid-edge normals 
n_mid  = 0.5 * (normal_p + normal_p(idx_j,:));

% 4. BUILD CONSTRAINT MATRICES (Au)
% -------------------------------------------------------------------------
% phi_k  = ((2 * h^2) / (kap * (1 - nu))) ./ (Lk.^2);
[t1_mid, t2_mid] = func_t(n_mid, t_ref);
phi_k = func_orthotrop_phi_k_(Lk, t1_mid, t2_mid, tsk, Hb, Hs);

% Match arguments: phi_k, Lk_row, n_mid components, tsk, RNi
[Au, Aphi, Agm, Adlt] = func_A_DKMQ(phi_k, Lk, n_mid, tsk, RNi);

% 5. GAUSS INTEGRATION LOOP
% -------------------------------------------------------------------------
r = 1 / sqrt(3);
xi_gs = [-r;  r;  r; -r];
et_gs = [-r; -r;  r;  r];

% Pre-calculate Basis local at Gauss Points for efficiency
[~, dN_ds_gs, dN_dt_gs]       = func_shape(xi_gs, et_gs);
[a1_gs, a2_gs, normal_gs, ~] = func_basloc(dN_ds_gs, dN_dt_gs, xp);

% Bubble Mode Derivatives (for enhanced performance/locking control)
[dP_ds_gs, dP_dt_gs] = func_dP(xi_gs, et_gs);

% t1_g, t2_g: [4x3] Local Cartesian basis vectors at Gauss points
% These define the local coordinate system for stress/strain calculation
[ac1_gs, ac2_gs]  = func_a_contr(a1_gs, a2_gs);
[t1_gs, t2_gs] = func_t_local(xp, normal_gs, t_method, t_option);

% -------------------------------------------------------------------------
% 3. CALCULATE STRESS/STRAIN AT GAUSS POINTS
% -------------------------------------------------------------------------
strain_gp = zeros(4, 8); % 4 Gauss Points x 8 Resultants
stress_gp = zeros(4, 8);
for idx = 1:4
    s  = xi_gs(idx);
    t  = et_gs(idx);

    t1 = t1_gs(idx,:);
    t2 = t2_gs(idx,:);

    a1 = a1_gs(idx,:);    % Covariant basis 1
    a2 = a2_gs(idx,:);    % Covariant basis 2

    ac1 = ac1_gs(idx,:);
    ac2 = ac2_gs(idx,:);

    % Shape Functions & Derivatives
    dN_ds = dN_ds_gs(idx,:);
    dN_dt = dN_dt_gs(idx,:); 
    dP_ds = dP_ds_gs(idx,:); 
    dP_dt = dP_dt_gs(idx,:); 
    
    % C. Inverse Jacobian
    C0 = func_C0(a1, a2, t1, t2);
    
    % D. B-Matrices
    Bm = func_Bm(dN_ds, dN_dt, t1, t2, C0);
    
    % Bbu: Inputs now match variables exactly (dP_ds, tsk, n_node, RNi, etc.)
    Bb = func_Bbu(dN_ds, dN_dt, dP_ds, dP_dt, t1, t2, C0, tsk, normal_p, RNi, Au, Adlt, ac1, ac2);
    
    % Shear Interpolation
    Ngm = 0.5 * [1-t,   0, 1+t,   0;
                   0, 1+s,   0, 1-s];
    Bs_gm = C0.' * Ngm * Agm; 
    Bs    = (Bs_gm * Aphi / Adlt) * Au;
    
       
    % --- Calculate Resultant Strains ---
    e_m = Bm * up;                                     % Membrane [exx, eyy, gxy]
    e_b = Bb * up;               % Curvature [kxx, kyy, kxy]
    e_s = Bs * up;               % Shear [gx, gy]
    
    strain_gp(idx, :) = [e_m.', e_b.', e_s.'];
    
    % --- Calculate Resultant Stresses (Forces/Moments per unit length) ---
    N_res = Hm * e_m + Hmb * e_b;                       % Membrane Forces [Nxx, Nyy, Nxy]
    M_res = Hmb.' * e_m + Hb * e_b;                     % Bending Moments [Mxx, Myy, Mxy]
    Q_res = Hs * e_s;                                   % Transverse Shear [Qx, Qy]
    
    stress_gp(idx, :) = [N_res.', M_res.', Q_res.'];
end


% -------------------------------------------------------------------------
% 4. EXTRAPOLATE FROM GAUSS POINTS TO NODES (Shape Function Method)
% -------------------------------------------------------------------------
% 1. Standard natural coordinates of the 4 corner nodes
xi_nodes = [-1;  1;  1; -1];
et_nodes = [-1; -1;  1;  1];

% 2. Scale them to the Gauss-centric coordinate system
% (Because Gauss points are at +/- 1/sqrt(3), we multiply by sqrt(3) 
% so the Gauss points become +/- 1, and the nodes get pushed outward)
r_extrap = xi_nodes * sqrt(3);
s_extrap = et_nodes * sqrt(3);

% 3. Build the Extrapolation Matrix dynamically
E_extrap = zeros(4, 4);
for i = 1:4
    % Evaluate your standard bilinear shape functions at the scaled coordinates
    [N_extrap, ~, ~] = func_shape(r_extrap(i), s_extrap(i));
    
    % Store the result as a row in the extrapolation matrix
    E_extrap(i, :) = N_extrap;
end

% 4. Multiply by Gauss point values
stress_e = E_extrap * stress_gp;
strain_e = E_extrap * strain_gp;

end

%==========================================================================
% LOCAL HELPER FUNCTIONS (Variable Names Synchronized)
%==========================================================================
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

function [dP_ds, dP_dt] = func_dP(s, t)
% FUNC_DP Derivatives of Enhanced Bubble/EAS modes
% These quadratic/cubic functions enrich the displacement field to capture
% curvature better and prevent locking.
s = s(:);
t = t(:);
dP_ds = zeros(4,4);
dP_dt = zeros(4,4);
dP_ds(:,1) = -s.*(1-t);        dP_dt(:,1) = -0.5.*(1-s.^2);
dP_ds(:,2) = 0.5.*(1-t.^2);    dP_dt(:,2) = -t.*(1+s);
dP_ds(:,3) = -s.*(1+t);        dP_dt(:,3) = 0.5.*(1-s.^2);
dP_ds(:,4) = -0.5.*(1-t.^2);   dP_dt(:,4) = -t.*(1-s);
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

function [ac1,ac2] = func_a_contr(a1, a2)
% Matches: a_contr_all = func_a_contr(a1_g, a2_g)
g11 = dot(a1, a1, 2);
g12 = dot(a1, a2, 2);
g22 = dot(a2, a2, 2);
inv_det = 1 ./ ((g11 .* g22) - (g12.^2));

ac1 = (a1 .* g22 - a2 .* g12) .* inv_det;
ac2 = (a2 .* g11 - a1 .* g12) .* inv_det;
end

function C0 = func_C0(a1, a2, t1, t2)
% FUNC_C0 Inverse Jacobian Matrix
% Maps derivatives from physical frame (local x,y) to natural frame (s,t).
% Used to transform B-matrix derivatives.
% C0 = inv(J) = [ds/dx ds/dy; dt/dx dt/dy]
j11 = dot(a1, t1); j12 = dot(a2, t1);
j21 = dot(a1, t2); j22 = dot(a2, t2);
detJ   = (j11 * j22) - (j12 * j21);
invDet = 1 / detJ;
C0 = [ j22 * invDet, -j12 * invDet;
      -j21 * invDet,  j11 * invDet];
end

function [t1n, t2n] = func_t(n_vec, v_ref) 
    % 1. Setup Rotation for Singularity Fallback
    ttd = 90; 
    rotd = [cosd(ttd)  0  sind(ttd);
            0          1  0;
           -sind(ttd)  0  cosd(ttd)]; % Fixed: was cos
    
    % Prepare the rotated reference in case of singularity
    rot_v_ref = v_ref * rotd;
    
    % 2. Ensure Normal is Unit
    n_vec = n_vec ./ vecnorm(n_vec, 2, 2); 
    
    % 3. Calculate Primary t2 (n x v_ref)
    % We calculate t2 first because v_ref is usually the "North" or "Fiber" direction
    t2n = cross(n_vec, repmat(v_ref, size(n_vec,1), 1), 2);
    
    % 4. Handle Singularities (where n is parallel to v_ref)
    mags = vecnorm(t2n, 2, 2);
    is_singular = (mags < 1e-6); 
    
    if any(is_singular)
        % Use the rotated reference for singular nodes
        % Fixed: Added (is_singular, :) to n_vec
        t2n(is_singular, :) = cross(n_vec(is_singular, :), repmat(rot_v_ref, sum(is_singular), 1), 2);
    end
    
    % 5. Final Orthogonalization
    % Normalize t2
    t2n = t2n ./ vecnorm(t2n, 2, 2); 
    
    % Calculate t1 (t2 x n) to ensure a right-handed system
    t1n = cross(t2n, n_vec, 2);
    t1n = t1n ./ vecnorm(t1n, 2, 2);
end

function [Au, Aphi, Agm, Adlt] = func_A_DKMQ(phi_k, Lk, normal_mid, tsk, RNi)
% Matches: get_Au_DKMQ(phi_k, Lk_row, ..., tsk, RNi)
% Renamed 't_sk' -> 'tsk' and 'RN_i' -> 'RNi'

normal_mid_x = normal_mid(:,1);
normal_mid_y = normal_mid(:,2);
normal_mid_z = normal_mid(:,3);

Aphi = -2/3 * diag(phi_k);
Adlt = -2/3 * diag(1 + phi_k);
Agm  =  0.5 * diag([Lk(1), Lk(2), -Lk(3), -Lk(4)]);

Au = zeros(4, 24);
for idx = 1:4
    node_curr = idx;
    node_next = mod(idx, 4) + 1;
    col_curr = (node_curr - 1) * 6;
    col_next = (node_next - 1) * 6;
    
    val_x = normal_mid_x(idx) / Lk(idx);
    val_y = normal_mid_y(idx) / Lk(idx);
    val_z = normal_mid_z(idx) / Lk(idx);
    
        % Fill Translational DOFs (Cols 1-3)
    Au(idx, col_curr+1 : col_curr+3) = [-val_x, -val_y, -val_z];
    Au(idx, col_next+1 : col_next+3) = [ val_x,  val_y,  val_z];
    
        % Fill Rotational DOFs (Cols 4-6)
    t_edge = tsk(idx,:); % Matches tsk input
    rot_curr = 0.5 * (t_edge * RNi(:,:,node_curr)); % Matches RNi
    rot_next = 0.5 * (t_edge * RNi(:,:,node_next));
    
    Au(idx, col_curr+4 : col_curr+6) = rot_curr;
    Au(idx, col_next+4 : col_next+6) = rot_next;
end
end

function Bm = func_Bm(dN_ds, dN_dt, t1, t2, C0)
% FUNC_BM Membrane Strain-Displacement Matrix
% Calculates in-plane strains (exx, eyy, gxy) from nodal displacements.
dN_ds = dN_ds(:);
dN_dt = dN_dt(:);
t1 = t1(:).';
t2 = t2(:).';

% Map derivatives to physical coordinates
dN = [dN_ds, dN_dt] * C0;
dN_dx  = dN(:,1);
dN_dy  = dN(:,2);

Bm = zeros(3, 24);
for idx = 1:4
    col_idx = (idx-1)*6 + (1:3); % Translational DOFs only
    dN_dx_i = dN_dx(idx); 
    dN_dy_i = dN_dy(idx);
    
    % Strain definitions: [du/dx; dv/dy; du/dy + dv/dx] projected on local t1/t2
    Bm(1, col_idx) = dN_dx_i * t1;
    Bm(2, col_idx) = dN_dy_i * t2;
    Bm(3, col_idx) = (dN_dy_i * t1) + (dN_dx_i * t2);
end
end

function Bbu = func_Bbu(dN_ds, dN_dt, dP_ds, dP_dt, t1, t2, C0, tsk, ...
    normal_corner, RNi, Au, Adlt, ac1, ac2)
dN_ds = dN_ds(:);
dN_dt = dN_dt(:);
dP_ds = dP_ds(:);
dP_dt = dP_dt(:);
t1 = t1(:).'; 
t2 = t2(:).';

% Shape function derivatives mapped to physical coords
dN = [dN_ds, dN_dt] * C0; 
dN_dx  = dN(:,1); 
dN_dy  = dN(:,2); 

dP = [dP_ds, dP_dt] * C0; 
dP_dx  = dP(:,1); 
dP_dy  = dP(:,2); 

dn_ds = dN_ds.' * normal_corner;  % gradien of normal vector
dn_dt = dN_dt.' * normal_corner; % gradien of normal vector

b_hat = [ dn_dt; -dn_ds ] * [ac2.', -ac1.']; % eq. 33
bc    = b_hat * C0; % eq.33
Nbc   = [dN_ds, dN_dt] * bc; % eq.31

% Standard Bending
Bb_bt = zeros(3, 24);
for idx = 1:4
    col_trans = (idx-1)*6 + (1:3);
    col_rot   = (idx-1)*6 + (4:6);
    
    V1 = t1 * RNi(:,:,idx); 
    V2 = t2 * RNi(:,:,idx);
    
    Bb_bt(1, col_trans) = t1 * Nbc(idx,1);
    Bb_bt(2, col_trans) = t2 * Nbc(idx,2);
    Bb_bt(3, col_trans) = (t1 * Nbc(idx,2)) + (t2 * Nbc(idx,1));
    
    Bb_bt(1, col_rot) = V1 * dN_dx(idx);
    Bb_bt(2, col_rot) = V2 * dN_dy(idx);
    Bb_bt(3, col_rot) = (V1 * dN_dy(idx)) + (V2 * dN_dx(idx));
end

% Bubble Bending
p1 = t1 * tsk.'; 
p2 = t2 * tsk.'; 

Bb_dlt = [ p1 .* dP_dx.';
           p2 .* dP_dy.';
          (p1 .* dP_dy.') + (p2 .* dP_dx.') ];

Bbu = Bb_bt + (Bb_dlt / Adlt * Au);
end

%{
function B_ttz = func_Bttz(N, normal)
    % FUNC_BTTZ B-matrix for Drilling DOFs regularization
    % Constructs the strain-displacement vector for the drilling rotation.
    % Only affects rotational DOFs (Cols 4-6).
    
    B_ttz = zeros(1,24);
    for idx = 1:4
        col_rot = (idx-1)*6 + (4:6);
        B_ttz(col_rot) = N(idx) * normal(idx,:);
    end
end
%}

%{
function check_alpha(alpha, Hm)
% CHECK_ALPHA Verifies if the penalty parameter is numerically safe.
    % Get reference stiffness (largest value in material matrix)
    ref_stiffness = max(abs(Hm(:)));
    if ref_stiffness < 1e-14, return; end
    
    ratio = alpha / ref_stiffness;
    
    if ratio < 1e-9
        warning('DKMQ24:AlphaTooSmall', ...
            'Alpha (%.2e) is extremely small. Risk of singularity.', alpha);
    elseif ratio > 1e-2
        warning('DKMQ24:AlphaTooLarge', ...
            'Alpha (%.2e) is too large. Risk of locking.', alpha);
    end
end
%}


function  phi_k = func_orthotrop_phi_k_(Lk_list,t1_list,t2_list,tsk_list,Hb,Hs)

% ensure input

phi_k = zeros(4,1);
for idx = 1:4
    Lk = Lk_list(idx);
    t1 = t1_list(idx,:);
    t2 = t2_list(idx,:);
    tsk = tsk_list(idx,:);

Ck = dot(t1,tsk);
Sk = dot(t2,tsk);

Rk1 = [Sk^2 Ck^2 Sk*Ck
       Ck^2 Sk^2 -Sk*Ck
      -2*Sk*Ck 2*Sk*Ck Sk^2-Ck^2];

Rk2 = [Sk Ck
      -Ck Sk];


Hbk = Rk1.' * Hb *Rk1;
Hsk = Rk2.' * Hs * Rk2;

inv_Hsk = inv(Hsk);

phi_k(idx) = (inv_Hsk(2,1) * Hbk(3,2) + inv_Hsk(2,2) * Hbk(2,2) ) * (12/Lk^2);

end

end
