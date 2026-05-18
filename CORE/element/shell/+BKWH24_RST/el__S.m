function [stress_e, strain_e] = el__S(xp, up, prop, normal_p, misc)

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

% 4. BUILD CONSTRAINT MATRICES (Au, Agm, Adlt)
% -------------------------------------------------------------------------
% The DKMQ formulation links the shear strains at the mid-edges to the 
% nodal DOFs to enforce the Kirchhoff constraint discretely.
% Au   : [4x24] Matrix linking nodal DOFs to edge shear strains
% Agm  : [4x4]  Geometric matrix scaling shear by edge lengths
% Adlt : [4x4]  Shear correction/bubble mode matrix
[Au, Agm, Adlt] = func_A_BKWH(Lk, n_mid, tsk, RNi);

% 5. GAUSS INTEGRATION LOOP
% -------------------------------------------------------------------------
% 2x2 Gauss Quadrature Rule
r = 1 / sqrt(3);
xi_gs = [-r;  r;  r; -r];  % Gauss points xi
et_gs = [-r; -r;  r;  r];  % Gauss points eta

% Pre-calculate Basis local at Gauss Points for efficiency
[~, dN_ds_gs, dN_dt_gs]       = func_shape(xi_gs, et_gs);
[a1_gs, a2_gs, normal_gs, dA_gs] = func_basloc(dN_ds_gs, dN_dt_gs, xp);

% Bubble Mode Derivatives (for enhanced performance/locking control)
[dP_ds_gs, dP_dt_gs] = func_dP(xi_gs, et_gs);

% t1_g, t2_g: [4x3] Local Cartesian basis vectors at Gauss points
% These define the local coordinate system for stress/strain calculation
% [t1_gs, t2_gs]                     = func_t(normal_gs, t_ref);
[t1_gs, t2_gs] = func_t_local(xp, normal_gs, t_method, t_option);


% Initialize Stiffness Sub-Matrices
Kb_dlt     = zeros(4,4);   % Bending stiffness (Bubble modes)
Kmb_dlt    = zeros(4,4);
Ks_dlt     = zeros(4,4);   % Shear stiffness (Bubble modes)
Ks_u_dlt   = zeros(24,4);  % Shear Coupling (Nodal-Bubble)

for idx = 1:4
    % --- A. Current Integration Point Data ---
    s  = xi_gs(idx);       % Current xi
    t  = et_gs(idx);       % Current eta
    dA = dA_gs(idx);       % Area Jacobian (det J)
    
    % Local Basis Vectors
    t1 = t1_gs(idx, :);    
    t2 = t2_gs(idx, :);    
    a1 = a1_gs(idx,:);    % Covariant basis 1
    a2 = a2_gs(idx,:);    % Covariant basis 2

    % Shape Functions & Derivatives
    dP_ds = dP_ds_gs(idx,:); 
    dP_dt = dP_dt_gs(idx,:); 
    
    % --- B. Jacobian Calculation ---
    % C0: [2x2] Inverse Jacobian Matrix mapping physical(x,y) -> natural(s,t)
    C0 = func_C0(a1, a2, t1, t2); 

    % 4. Bubble Mode Bending Matrix [3x4]
    Bb_dlt  = func_Bbdlt(dP_ds, dP_dt, t1, t2, C0, tsk);     
    
    % --- D. Shear Interpolation (DKMQ Core) ---
    % Ngm: [2x4] Natural gamma shape functions. 
    % These interpolate the shear constraints from the edges to the interior.
    Ngm   = 0.5 * [1-t, 0,   1+t, 0;
                   0,   1+s, 0,   1-s];
                   
    
    % Transform interpolated edge shears to physical shear strains
    Bs_gm  = C0.' * Ngm * Agm; 
    
    % Map to Nodal DOFs and Bubble DOFs
    Bs_u   = Bs_gm * Au;       % Shear B-Matrix (Nodal)  [2x24]
    Bs_dlt = Bs_gm * Adlt;     % Shear B-Matrix (Bubble) [2x4]

    % 2. Bending Part (Nodal, Bubble, and Coupling)
    Kb_dlt     = Kb_dlt + (Bb_dlt.' * Hb * Bb_dlt) * dA;
    Kmb_dlt     = Kmb_dlt + (Bb_dlt.' * Hmb * Bb_dlt) * dA;

    % 3. Shear Part (Nodal, Bubble, and Coupling)
    Ks_dlt     = Ks_dlt + (Bs_dlt.' * Hs * Bs_dlt) * dA;
    Ks_u_dlt   = Ks_u_dlt + (Bs_u.' * Hs * Bs_dlt) * dA;
end

% 6. STATIC CONDENSATION (Hybrid-Mixed)
% -------------------------------------------------------------------------
% We condense the Bubble DOFs (dlt) out of the system to return a standard 
% 24x24 element stiffness matrix. This improves accuracy without increasing 
% global system size.K_dlt   = Kb_dlt + Ks_dlt + Kmb_dlt + Kmb_dlt.';

% Combine pure bubble parts
K_dlt   = Kb_dlt + Ks_dlt + Kmb_dlt + Kmb_dlt.';      % Total Bubble Stiffness [4x4]

% Combine coupling parts
% Note: Using Ks_u_dlt only (neglecting bending coupling) is a common 
% variant in DKMQ to maintain stability in distorted meshes.
K_u_dlt = Ks_u_dlt;   % [24x4] Coupling Matrix
u_bubble = -K_dlt \ (K_u_dlt.' * up);

% -------------------------------------------------------------------------
% 3. CALCULATE STRESS/STRAIN AT GAUSS POINTS
% -------------------------------------------------------------------------
strain_gp = zeros(4, 8); % 4 Gauss Points x 8 Resultants
stress_gp = zeros(4, 8);

for idx = 1:4
    s = xi_gs(idx); 
    t = et_gs(idx); 
    
    t1 = t1_gs(idx, :); 
    t2 = t2_gs(idx, :);    
    
    a1 = a1_gs(idx,:);  
    a2 = a2_gs(idx,:);    
    
    C0 = func_C0(a1, a2, t1, t2); 
    
    % Get all B-matrices
    Bm     = func_Bm(dN_ds_gs(idx,:), dN_dt_gs(idx,:), t1, t2, C0);                              
    Bb_u   = func_Bbu(dN_ds_gs(idx,:), dN_dt_gs(idx,:), t1, t2, C0, normal_p, RNi);         
    Bb_dlt = func_Bbdlt(dP_ds_gs(idx,:), dP_dt_gs(idx,:), t1, t2, C0, tsk);                      
    
    Ngm    = 0.5 * [1-t, 0, 1+t, 0; 0, 1+s, 0, 1-s];
    Bs_gm  = C0.' * Ngm * Agm; 
    Bs_u   = Bs_gm * Au;       
    Bs_dlt = Bs_gm * Adlt;  
    
    % --- Calculate Resultant Strains ---
    e_m = Bm * up;                                     % Membrane [exx, eyy, gxy]
    e_b = Bb_u * up + Bb_dlt * u_bubble;               % Curvature [kxx, kyy, kxy]
    e_s = Bs_u * up + Bs_dlt * u_bubble;               % Shear [gx, gy]
    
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
% LOCAL HELPER FUNCTIONS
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

%{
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
%}

function [Au, Agm, Adlt] = func_A_BKWH(Lk, n_mid, tsk, RNi)
% FUNC_A Constructs DKMQ Shear Constraint Matrices
%
% This function maps the nodal degrees of freedom to the shear strains
% defined at the mid-points of the element edges.
%
% Inputs:
%   Lk    : Edge lengths
%   n_mid : Mid-edge normal vectors
%   tsk   : Edge tangent vectors
%   RNi   : Nodal rotation matrices
% Outputs:
%   Au    : [4x24] Displacement -> Shear Strain mapping
%   Agm   : [4x4]  Geometric scaling factors
%   Adlt  : [4x4]  Shear Bubble mode factors

nx_mid = n_mid(:,1);
ny_mid = n_mid(:,2);
nz_mid = n_mid(:,3);

% Adlt: Shear correction/bubble factors (fixed values for DKMQ)
Adlt = -2/3*diag([1 1 1 1]);
% Agm: Geometric scaling based on edge lengths
Agm  =  0.5 * diag([Lk(1), Lk(2), -Lk(3), -Lk(4)]);

Au   = zeros(4, 24);
for idx = 1:4
    node_curr = idx;
    node_next = mod(idx, 4) + 1;
    col_curr = (node_curr - 1) * 6;
    col_next = (node_next - 1) * 6;
    
    val_x = nx_mid(idx) / Lk(idx);
    val_y = ny_mid(idx) / Lk(idx);
    val_z = nz_mid(idx) / Lk(idx);
    
    % Fill Translational DOFs (Cols 1-3)
    Au(idx, col_curr+1 : col_curr+3) = [-val_x, -val_y, -val_z];
    Au(idx, col_next+1 : col_next+3) = [ val_x,  val_y,  val_z];
    
    % Fill Rotational DOFs (Cols 4-6)
    t_edge   = tsk(idx,:);
    rot_curr = 0.5 * (t_edge * RNi(:,:,node_curr));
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

function Bbu = func_Bbu(dN_ds, dN_dt, t1, t2, C0, normal_corner, RNi)
% FUNC_BBU Bending Strain-Displacement Matrix (Displacement part)
% Links nodal rotations and translations to curvature strains.
dN_ds = dN_ds(:); 
dN_dt = dN_dt(:); 
t1 = t1(:).'; 
t2 = t2(:).';

% Normal derivatives mapped to physical coords
dn_ds  = dN_ds.' * normal_corner; 
dn_dt  = dN_dt.' * normal_corner; 
dn_phy = [dn_ds.' dn_dt.'] * C0;
dn_dx  = dn_phy(:,1); 
dn_dy  = dn_phy(:,2); 

% Shape function derivatives mapped to physical coords
dN = [dN_ds, dN_dt] * C0; 
dN_dx  = dN(:,1); 
dN_dy  = dN(:,2); 

% Curvature parameters (Second fundamental form derivatives)
rr  = -t1 * dn_dx * 0; 
ss1 = -t1 * dn_dy * 0; 
ss2 = -t2 * dn_dx * 0; 
ss  = (ss1 + ss2) / 2;
tt  = -t2 * dn_dy * 0;

Bbu = zeros(3, 24);
for idx = 1:4
    col_trans = (idx-1)*6 + (1:3);
    col_rot   = (idx-1)*6 + (4:6);
    
    % Rotational contributions (Direct rotation of the node)
    V1_i = t1 * RNi(:,:,idx);
    V2_i = t2 * RNi(:,:,idx);
    Bbu(1, col_rot) = V1_i * dN_dx(idx);
    Bbu(2, col_rot) = V2_i * dN_dy(idx);
    Bbu(3, col_rot) = V1_i * dN_dy(idx) + V2_i * dN_dx(idx);
    
    % Translational contributions (Coupling due to shell curvature)
    B_thtz_i = 0.5 * (t2 * dN_dx(idx) - t1 * dN_dy(idx));
    Bbu(1, col_trans) = -ss * B_thtz_i;
    Bbu(2, col_trans) =  ss * B_thtz_i;
    Bbu(3, col_trans) = (rr - tt) * B_thtz_i;
end
end

%{
function Bbus = func_Bbus(dN_ds, dN_dt, t1, t2, C0, normal_corner)
% FUNC_BBUS Bending Matrix for Shear Coupling (Translational part only)
% Used for stabilized coupling in distorted meshes.
% Identical to Bbu but skips rotational columns (sets them to zero).
dN_ds = dN_ds(:); 
dN_dt = dN_dt(:); 
t1 = t1(:).';
t2 = t2(:).';

dn_ds  = dN_ds.' * normal_corner; 
dn_dt  = dN_dt.' * normal_corner; 
dn_phy = [dn_ds.' dn_dt.'] * C0; 
dn_dx  = dn_phy(:,1); 
dn_dy  = dn_phy(:,2); 

dN = [dN_ds, dN_dt] * C0; 
dN_dx  = dN(:,1); 
dN_dy  = dN(:,2); 

rr  = -t1 * dn_dx;
ss1 = -t1 * dn_dy;
ss2 = -t2 * dn_dx;
ss  = (ss1 + ss2) / 2;
tt  = -t2 * dn_dy;

Bbus = zeros(3, 24);
for idx = 1:4
    col_trans = (idx-1)*6 + (1:3);
    B_thtz_idx = 0.5 * (t2 * dN_dx(idx) - t1 * dN_dy(idx));
    Bbus(1, col_trans) = -ss * B_thtz_idx;
    Bbus(2, col_trans) =  ss * B_thtz_idx;
    Bbus(3, col_trans) = (rr - tt) * B_thtz_idx;
end
end
%}

function Bbdlt = func_Bbdlt(dP_ds, dP_dt, t1, t2, C0, tsk)
% FUNC_BBDLT B-matrix for Bubble/EAS modes
% Maps internal bubble parameters to bending curvature strains.
dP_ds = dP_ds(:);
dP_dt = dP_dt(:);
t1 = t1(:).';
t2 = t2(:).';

% Map bubble derivatives to physical frame
dP = [dP_ds, dP_dt] * C0;
dP_dx = dP(:, 1).';
dP_dy = dP(:, 2).';

% Project onto local basis
dot_t1 = t1 * tsk.';
dot_t2 = t2 * tsk.';

Bbdlt = [
    dot_t1 .* dP_dx;
    dot_t2 .* dP_dy;
    (dot_t1 .* dP_dy) + (dot_t2 .* dP_dx)
    ];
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