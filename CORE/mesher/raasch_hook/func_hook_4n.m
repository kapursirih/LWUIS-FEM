function [geom,bc,mat,force,res]=func_hook_4n(FEM,varargin)
%--------------------------------------------------------------------------
% FUNC_HOOK_4N Generates a hook geometry (4-node elements)
%
% Usage:
%   [geom, bc, mat, force, res] = func_hook_4n(FEM)             % Use default mat
%   [geom, bc, mat, force, res] = func_hook_4n(FEM, my_mat)     % Use custom mat
%
% Inputs:
%   FEM      : Struct containing .num_div, .num_dof
%   varargin : (Optional) Material struct to override defaults
%--------------------------------------------------------------------------
% LIST OF VARIABLES
%--------------------------------------------------------------------------
% FEM
% FEM.elem_name      = element formulation type (e.g., 'MITC4')
% FEM.num_div        = number of mesh divisions (mesh density input)
% FEM.num_dof        = number of DOF per node (e.g., 6)
% FEM.coef_fic       = coefficient fictive / penalty factor (10^-3)
%
% geom
% geom.xyz           = node coordinates [...; xi, yi, zi; ...]
% geom.conn          = node connectivity [...; ELi_1, ELi_2, ... ELi_n; ...]
% geom.n_avg         = average normal vector [...; nxi, nyi, nzi; ...]
% geom.n_geo         = geometric/real normal vector [...; nxi, nyi, nzi; ...]
% geom.t_ref         = reference tangent vector (default [1;0;0])
% geom.U_nodal       = displacement matrix in node style [...; Ui_1, Ui_2, ... Ui_n; ...]
% geom.F_nodal       = applied force matrix in node style [...; Fi_1, Fi_2, ... Fi_n; ...]
% geom.R_nodal       = reaction matrix in node style [...; Ri_1, Ri_2, ... Ri_n; ...]
% geom.node_grid     = grid of the nodes, contains 3 layer [...;ngij;...]
%
% bc (Boundary Conditions)
% bc.presc           = prescribed matrix [...; pc_node, val_dof1, val_dof2, ... val_dofn; ...]
% bc.fixity          = restraint matrix, free=0, lock=1, [...; rs_node, rs1, rs2, ... rsn; ...]
% bc.fixity_grid     = structured map of restraints (dim1=x, dim2=y, dim3=dof values)
%
% mat
% mat.E              = modulus young
% mat.nu             = poisson's ratio
% mat.h              = thickness
% mat.kappa          = shear correction factor
% mat.H_mem          = membrane material matrix (Constitutive)
% mat.H_ben          = bending material matrix (Constitutive)
% mat.H_shr          = shear material matrix (Constitutive)
% mat.D_mem          = membrane rigidity matrix (Integrated)
% mat.D_ben          = bending rigidity matrix (Integrated)
% mat.D_shr          = shear rigidity matrix (Integrated)
%
% force
% force.body         = body force vector [bx; by; bz; mx; my; mz]
% force.edge         = distributed force between 2 nodes [...; n1_ID, n2_ID, fx, fy, fz, ...;]
% force.nodal        = nodal force [...; node_i, fx, fy, fz, ...;]
%
% glob
% glob.K             = global stiffness matrix K
% glob.F             = global force vector F
% glob.U             = global displacement vector U
%
% res
% res.ID             = result ID / load case ID
% res.coef_norm      = normalize coefficient on result
% res.val_nodal      = result matrix in node style [...; val_1, val_2, ... val_n; ...]
%--------------------------------------------------------------------------


% 1. SETTINGS & DEFAULTS
%--------------------------------------------------------------------------
n_div1 = FEM.num_div1;  % Mesh density
n_div2 = FEM.num_div2;  % Mesh density
n_dof = FEM.num_dof;  % Degrees of freedom
n_split = 1; % split the 1 element to n_split (useful for triangular)
n_elem_nodes = 4; % (quadrilateral=4, triangular=3)

% Default Material Properties
default_mat.E     = 3.3e3;
default_mat.h     = 2.0;
default_mat.nu    = 0.3;
default_mat.kappa = 5/6;

% Merge User Material (if provided) with Defaults
mat=default_mat;
if nargin > 1 && isstruct(varargin{1})
    user_mat=varargin{1};
    f_names = fieldnames(user_mat);
    for k = 1:numel(f_names)
        % overwrite default with user value
        mat.(f_names{k}) = user_mat.(f_names{k});
    end
end


% 2. GEOMETRY PARAMETERS (The "Hook" Shape)
R1  = 14;
R2  = 46;
b   = 20;
alp = 60 * (pi/180);

% Grid density multipliers

n_z = n_div1;
n_arc1 = 0.5*n_div2;
n_arc2 = 0.5*n_div2;

% Generate Profile Curves (X, Y)
tht1 = linspace(0, -alp, n_arc1+1); % array of angle-1 (from x-axis)
x1   = -R1 * sin(tht1); % coordinate-x on first angle
y1   =  R1 * cos(tht1); % coordinate-y  on first angle

xb   = (R1 + R2) * sin(alp); % center point-x of second angle radius
yb   = (R1 + R2) * cos(alp); % center point-y  of second angle radius

tht2 = linspace(-alp, pi()/2, n_arc2+1); % array of angle-2 (from x-axis)
x2   = xb + R2 * sin(tht2); % coordinate-x on second angle
y2   = yb - R2 * cos(tht2); % coordinate-y on second angle

x_profile    = [x1 x2(2:end)]; % combine node coordinate-x by angle-1 and angle-2
y_profile    = [y1 y2(2:end)]; % combine node coordinate-y by angle-1 and angle-2
z_profile    = linspace(-b/2,b/2,n_z+1); % z range from -b/2 to b/2
tht_profile  = [tht1 tht2(2:end)]; % combine angle (fromm x-axis) by angle-1 and angle-2

num_rows    = length(x_profile);
num_cols    = length(z_profile);
num_nodes   = num_rows * num_cols;
num_elems   = (num_rows-1) * (num_cols-1) * n_split;

% generate for node and normal vectormesh
geom.xyz        = zeros(num_nodes,3);
geom.normal_ril = zeros(num_nodes,3);
geom.node_map = zeros(num_rows,num_cols); %loop preparation

idx = 0;
for j = 1:num_cols
    for i = 1:num_rows
        idx = idx + 1;
        geom.xyz(idx,:)    = [x_profile(i) y_profile(i) z_profile(j)]; % node coordinate [x,y,z]
        geom.normal_ril(idx,:)  = [-sin(tht_profile(i)) cos(tht_profile(i)) 0]; % geometric normal (radial direction in xy plane)
        geom.node_map(i,j) = idx; %node ID mapping, i=theta mesh, j=length mesh
    end
end

% default reference tangent t1
geom.t_ref = [1;0;0];

% 4. GENERATE ELEMENT CONNECTIVITY (geom.conn)
%----------------------------------------------------------------------
geom.conn=zeros(num_elems,n_elem_nodes);
idx=0; %loop preparation
for j = 1:num_cols-1
    for i = 1:num_rows-1
        idx = idx + 1;
        % counter-clockwise ordering: (i,j) -> (i+1,j) -> (i+1,j+1) -> (i,j+1)
        n1 = geom.node_map(i,   j);
        n2 = geom.node_map(i+1, j);
        n3 = geom.node_map(i+1, j+1);
        n4 = geom.node_map(i,   j+1);
        geom.conn(idx,:)=[n1, n2, n3, n4];
    end
end

% Calculate Average Normals using LOCAL FUNCTION
[geom.normal_avg,~] = func_avg_norm(geom.conn,geom.xyz); % vector normal average

% 5. BOUNDARY CONDITIONS (bc)
%----------------------------------------------------------------------
% RStype Definition (Based on your switch case)
% Rows: 1=Z_min_Edge, 2=Tip_Edge, 3=Z_max_Edge, 4=Root_Edge
switch n_dof
    case 5, RStype = [0 0 0 0 0; 0 0 0 0 0; 0 0 0 0 0; 1 1 1 1 1];
    case 6, RStype = [0 0 0 0 0 0; 0 0 0 0 0 0; 0 0 0 0 0 0; 1 1 1 1 1 1];
end

bc.fixity_grid = zeros(num_rows, num_cols, n_dof);
% Apply Restraints based on Geometry Indices (first col. -> last row -> last col -> first row)
for k = 1:n_dof
    % 1. Edge at minimum Z (First Column)
    if RStype(1,k), bc.fixity_grid(:, 1, k) = 1; end

    % 2. Edge Tip (Last Row)
    if RStype(2,k), bc.fixity_grid(end, :, k) = 1; end

    % 3. Edge at maximum Z (Last Column)
    if RStype(3,k), bc.fixity_grid(:, end, k) = 1; end

    % 4. Edge Root (First Row)
    if RStype(4,k), bc.fixity_grid(1, :, k) = 1; end
end
bc.fixity=[geom.node_map(:) reshape(bc.fixity_grid,[],n_dof)];
bc.presc=func_BC_style2(bc.fixity); % convert boundary condition style

% 6. FORCES (force)
%----------------------------------------------------------------------
ID=func_IDloc(geom.node_map,'BC');
load_dof=zeros(1, n_dof);
load_dof(3)=1/b;
force.nodal=func_dist_force(geom.xyz,ID,n_dof,load_dof);
force.body=zeros(n_dof,1); % body force on dof 1,2,3,..
force.edge=[1 2 zeros(1, n_dof)]; % distributed force on dof 1,2,3...

% 7. RESULTS PREP (res)
%----------------------------------------------------------------------
res.ID=func_IDloc(geom.node_map,'BC mid');

end