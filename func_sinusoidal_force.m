%{

RStype=[0 0 0 0 0 0
    0 0 0 0 0 0
    0 0 0 0 0 0
    0 0 0 0 0 0]
num_dof =6
L = 80

N1=32
N2=40
magn= 1
[nodeID,xyz,conn,RS,RSmap]=func_shell_cylind_4n(20,L,N1,N2,RStype,num_dof)



[nhat_avg, t1, t2, num_count]=func_normal_avg(conn,xyz)


f0= 2

[F,force_node] = trial(conn, xyz, nhat_avg, f0, 2*L, num_dof)

magn=1
force = F.*nhat_avg*magn;


trimesh(conn,xyz(:,1),xyz(:,2),xyz(:,3))
hold on
quiver3(xyz(:,1),xyz(:,2),xyz(:,3),force(:,1),force(:,2),force(:,3))
axis equal
hold off

%}


function [F_glob,F_nodal] = func_sinusoidal_force(conn, xyz, normal_avg, f0, L, num_dof)
% INPUT
% xyz : [num_node x 3] cartesian coordinate of nodes
% nn   : [num_node x 3] normal vector of nodes
% tt  : [num_node x 1] cylindrical angle of nodes
% f0  : force magnitude
% L   : length of cylindrical shell
% num_dof : number of dof (5, 6,...)

r    = 0.577350269189626; % Gauss point location (1/sqrt(3))
xi_gs = [-r;  r;  r; -r];  % Gauss points xi
et_gs = [-r; -r;  r;  r];  % Gauss points eta
[N_gs_list, dN_ds_list, dN_dt_list] = func_shape(xi_gs, et_gs);

% Ensure coordinates are column vectors (4x1) to prevent dimension errors
num_node = size(xyz,1);
num_gs = size(xi_gs,1);
num_elem = size(conn,1);
F_magn = zeros(num_node,1);
F_nodal = zeros(num_node,num_dof);
for ii = 1: num_elem
    node_elem = conn(ii,:);
    xyz_elem = xyz(node_elem,:);
    [~, ~, ~, dA_gs_elem] = func_basloc(dN_ds_list, dN_dt_list, xyz_elem);

    for jj = 1:num_gs
        dA_gs = dA_gs_elem(jj);
        N_gs = N_gs_list(jj,:);

        xyz_gs = N_gs * xyz_elem;
        x_gs = xyz_gs(1);
        y_gs = xyz_gs(2);
        magn_gs = f0 * sin(pi * x_gs / L) * sin(pi * y_gs / L);
        F_magn(node_elem) = F_magn(node_elem) + magn_gs * N_gs.' * dA_gs;
    end
end
% F_nodal(:,3) = F_magn;
F_nodal(:,1:3) = F_magn .* normal_avg;
F_glob = reshape(F_nodal.',[],1);

%{
% 1. Calculate the scalar magnitude of the force at each node
%    We take the 2-norm (Euclidean length) of the Fx, Fy, Fz components
nodal_force_magnitudes = vecnorm(F_nodal(:, 1:3), 2, 2);

% 2. Create the surface plot using patch
figure('Name', 'Pressure Load Distribution');
patch('Vertices', xyz, ...
      'Faces', conn, ...
      'FaceVertexCData', nodal_force_magnitudes, ...
      'FaceColor', 'interp', ...   % Interpolates colors smoothly across elements
      'EdgeColor', '#444444', ...  % Dark grey mesh lines (or use 'none' to hide lines)
      'FaceAlpha', 0.9);           % Slight transparency

% 3. Formatting the plot
colorbar;                  % Show the color scale
colormap('turbo');         % 'turbo' or 'jet' are great for load distributions
axis equal;                % Keep the cylinder proportions realistic
view(3);                   % Set to a 3D isometric view
grid on;
title('Pressure Load Magnitude on Cylindrical Shell');
xlabel('X Axis'); 
ylabel('Y Axis'); 
zlabel('Z Axis');
%}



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

