%{
clear
clc

FEM.num_mesh1 = 4
FEM.num_mesh2 = 4
FEM.num_dof = 6;
FEM.fixity_code = [" ";"WY";"VXZ"; "UY";]; % AB - BC - CD - DA
FEM.L = 1;
FEM.h = 1/1000;
FEM.Lb = 0.5 * FEM.h ^ 0.5;
FEM.Lb = 6 * FEM.h ^ 0.5
FEM.f0 = 1;
[FEM, geom, bc]=func_hyperbolid_radial_incrmesh(FEM)


f0= [0;0;1;0;0;0];

[F_nodal,F_nodal] = trial(FEM,geom)

magnifier=1



trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3))
hold on
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3),F_nodal(:,1),F_nodal(:,2),F_nodal(:,3))
axis equal
hold off
%}

function [F,F_nodal] = func_plate_sinusforce_gs_ele(FEM,geom)
% INPUT
% xyz : [num_node x 3] cartesian coordinate of nodes
% nn   : [num_node x 3] normal vector of nodes
% tt  : [num_node x 1] cylindrical angle of nodes
% f0  : force magnitude
% L   : length of cylindrical shell
% num_dof : number of dof (5, 6,...)
xyz = geom.xyz;
conn = geom.conn;
num_dof = FEM.num_dof;
f0 = FEM.f0;
% normal_ril_nodal = geom.normal_ril_nodal;

r    = 0.577350269189626; % Gauss point location (1/sqrt(3))
xi_gs = [-r;  r;  r; -r];  % Gauss points xi
et_gs = [-r; -r;  r;  r];  % Gauss points eta

% Ensure coordinates are column vectors (4x1) to prevent dimension errors
num_node = size(xyz,1);
num_gs = size(xi_gs,1);
num_elem = size(conn,1);
fn = zeros(3,num_node); % preallocate
F_nodal = zeros(num_node,num_dof); % preallocate

% first loop on the gauss point, second loop on element connectivity
for ii = 1: num_elem
    node_elem = conn(ii,:); % get the node ID of the element
    xyz_elem = xyz(node_elem,:); % geth the xyz of the node
    % normal_ril_elem = normal_ril_nodal(node_elem,:)
    for jj = 1:num_gs
        s = xi_gs(jj); % the xi of gauss point
        t = et_gs(jj); % the eta of gauss point

        % get the shape function, and get the element area
        [N, dN_ds, dN_dt] = func_shape(s, t);
        [~, ~, normal_ele_gs_elem, dA_gs_elem] = func_basloc(dN_ds, dN_dt, xyz_elem);

        xyz_gs = N * xyz_elem;
        % normal_ril_gs_elem = N * normal_ril_elem;
        x_gs = xyz_gs(1); 
        z_gs = xyz_gs(3);
        tt_gs = atan(z_gs / x_gs);
        p = f0 * cos(2 * tt_gs);
        p_trac = p * normal_ele_gs_elem.';
        fn(:,node_elem) = fn(:,node_elem) + p_trac * N * dA_gs_elem;
    end

end
    F_nodal(:,1:3) = fn.';
    F = reshape(F_nodal.',[],1);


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

