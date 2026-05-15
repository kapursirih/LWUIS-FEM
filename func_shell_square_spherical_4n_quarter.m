%{
clear
clc
close all

FEM.num_mesh1 = 32
FEM.num_mesh2 = 32
FEM.num_dof = 6
FEM.Lx = 1;
FEM.Ly = 1;
FEM.R = 1;
FEM.fixity_code = ["WY";"UY";"VX";"WX"];
FEM.fixity_code = ["WY";"WX";"WY";"WX"]; % 1/4 model
[geom,bc,res]=trial(FEM);

figure(1);
val = bc.fixity(:,2);
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)); % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*1, val*0, val*0); % plot result

title('boundary-1', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
% axis equal
view(128,32)
hold off

figure(2);
val = bc.fixity(:,3);
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*0, val*1, val*0) % plot result

title('boundary-2', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
axis equal
view(128,32)
hold off

figure(3)
val = bc.fixity(:,4)
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*0, val*0, val*1) % plot result

title('boundary-3', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
axis equal
view(128,32)
hold off

figure(4);
val = bc.fixity(:,5);
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*1, val*0, val*0) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*0.85, val*0, val*0) % plot result

title('boundary-4', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
axis equal
view(128,32)
hold off

figure(5);
val = bc.fixity(:,6);
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*0, val*1, val*0) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*0, val*0.85, val*0) % plot result

title('boundary-5', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
axis equal
view(128,32)
hold off

figure(6);
val = bc.fixity(:,7);
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*0, val*0, val*1) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*0, val*0, val*0.85) % plot result

title('boundary-6', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
view(128,32)
axis equal
hold off

figure(7);
val = geom.F_nodal;
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val(:,1)*1, val(:,2)*1, val(:,3)*1) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val(:,1)*1, val(:,2)*1, val(:,3)*1) % plot result

title('normal_ril', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
view(128,32)
axis equal
hold off

% gap=1/100*FEM.R
% plot_normal=quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3),geom.normal_ril(:,1),geom.normal_ril(:,2),geom.normal_ril(:,3)) % plot result

% text(geom.xyz(:,1)+gap,geom.xyz(:,2)+gap,geom.xyz(:,2)*0+gap,num2str([1:size(geom.xyz,1)].'))

% --- ADDED LABELS HERE ---


%}

function [geom,bc,res]=func_shell_square_spherical_4n_quarter(FEM)% function [nodeID,node,EL,RS]=func_platsq_4n(Lx,Ly,Nx,Ny,RStype,ndof,theta)

% 1. SETTINGS & DEFAULTS
%--------------------------------------------------------------------------
% FEM.num_mesh2 = FEM.num_mesh1;
% FEM.num_mesh3 = 1;
% FEM.fixity_code = ["WY";"UY";"VX";"WX"];
% FEM.Lx = 1000;
% FEM.Ly = 500;
% FEM.h  = 100;

% default general parameter
num_mesh1 = FEM.num_mesh1;
num_mesh2 = FEM.num_mesh2;
num_mesh3 = 1;
num_dof = FEM.num_dof;
num_elem_nodes = 4; %1 element = xx node
num_split = 1; % split, square=1
theta = 0;

% default geometry
Lx = FEM.Lx;
Ly = FEM.Ly;
R = FEM.R;


num_x    = num_mesh1+1;
num_y    = num_mesh2+1;
num_z    = num_mesh3;
num_nodes   = num_x * num_y * num_z;
num_elems   = (num_x-1) * (num_y-1) * (num_z-1) * num_split;

%% node koordinat x y
range_x = linspace(-Lx/2, 0, num_x);
range_y = linspace(-Ly/2, 0, num_y);
range_z = linspace(0,0,num_z);
xyz = zeros(num_nodes,3);
node_map = zeros(num_x, num_y, num_z);
normal_ril = zeros(num_nodes,3);
idx = 0;
for kk=1:length(range_z)
    for jj=1:length(range_y) % increment of each line (move aligned to y axis)
        for ii=1:length(range_x) % increment of each line (move aligned to x axis)
            idx = idx + 1;
            x = range_x(ii);
            y = range_y(jj);
            z = sqrt(R^2 - x^2 - y^2)  ;
       
            xyz(idx,:) = [x y z];

            normal_ril(idx,:) = [x y z] / sqrt(x^2 + y^2 +z^2) ;
            
            node_map(ii,jj,kk) = idx;
        end
    end
end

% skew transformation
ky=cos(theta); ks=tan(theta);
T_shear = [1 ks 0
    0 1  0
    0 0  1];
T_scale = [1 0  0
    0 ky 0
    0 0  1];
T_skew= T_shear * T_scale;
xyz= xyz * T_skew.';

geom.xyz = xyz;
geom.normal_ril = normal_ril;
geom.node_map = node_map;

% default reference tangent t1
geom.t_ref = [1;0;0];

% generate data matriks element
conn=zeros(num_elems,num_elem_nodes);
idx=0;
for jj = 1:num_mesh2
    for ii = 1:num_mesh1
        idx = idx + 1;
        conn(idx,:)=[node_map(ii, jj), ...
            node_map(ii + 1, jj), ...
            node_map(ii + 1, jj + 1), ...
            node_map(ii, jj + 1)];
    end
end
geom.conn = conn;

% Calculate Average Normals using LOCAL FUNCTION
[geom.normal_avg,~] = func_normal_avg(geom.conn,geom.xyz); % vector normal average

%----------------------------------------------------------------------
fixity_code = FEM.fixity_code;
fixity_type = zeros(size(fixity_code,1),num_dof);
for jj=1: length(fixity_code)
    code_row = char(fixity_code(jj));
    for ii=1: length(code_row)
        code = code_row(ii);
        switch code
            case 'U'
                fixity_type(jj,1) = 1;
            case 'V'
                fixity_type(jj,2) = 1;
            case 'W'
                fixity_type(jj,3) = 1;
            case 'X'
                fixity_type(jj,4) = 1;
            case 'Y'
                fixity_type(jj,5) = 1;
            case 'Z'
                fixity_type(jj,6) = 1;
        end
    end
end

% mid_nodes = node_map((end+1)/2,(end+1)/2);       % Bottom (Row 1)

edge_nodes{1,:} = node_map(:, 1);       % Bottom (Row 1)
edge_nodes{2,:} = node_map(end, :);   % Right (Last Col)
edge_nodes{3,:} = node_map(:, end);     % Top (Last Row)
edge_nodes{4,:} = node_map(1, :);     % Left (First Col)

corner_nodes(1) = node_map(1, 1);       % Bottom (Row 1)
corner_nodes(2) = node_map(end, 1);   % Right (Last Col)
corner_nodes(3) = node_map(end, end);     % Top (Last Row)
corner_nodes(4) = node_map(1, end);     % Left (First Col)

% mid_edge_nodes(1) = edge_nodes(1,(end+1)/2);       % Bottom (Row 1)
% mid_edge_nodes(2) = edge_nodes(2,(end+1)/2);   % Right (Last Col)
% mid_edge_nodes(3) = edge_nodes(3,(end+1)/2);     % Top (Last Row)
% mid_edge_nodes(4) = edge_nodes(4,(end+1)/2);     % Left (First Col)

fixity = zeros(num_nodes,num_dof);
for ii=1:size(edge_nodes,1)
    for jj=1:size(edge_nodes,2)
        for kk=1:num_dof
            idx_nodes=edge_nodes{ii,jj};
            if  fixity_type(ii,kk) == 1
                fixity(idx_nodes,kk) = fixity_type(ii,kk);
            end
        end
    end
end

fixity_map=zeros(num_x,num_y,num_dof);
for kk=1:num_dof
    for jj=1:size(fixity_map,2)
        for ii=1:size(fixity_map,1)
            idx_node = node_map(ii,jj);
            if fixity(idx_node,kk) == 1
                fixity_map(ii,jj,kk) = fixity(idx_node,kk);
            end
        end
    end
end

fixity_node = [(1:num_nodes).' fixity];
fixity_node(end,6+1) = 1; % override for 1 dof-6 on the node-1
presc=func_BC_style2(fixity_node); % convert boundary condition style
bc.presc = presc;
bc.fixity = fixity_node;
bc.fixity_map = fixity_map;


% 7. RESULTS PREP (res)
%----------------------------------------------------------------------
res.ID=func_IDloc(geom.node_map,'end');

end



%% Plot
%{
for i=1:size(EL,1)
    for j=1:size(EL,2)-1
    xl=[node(EL(i,j),1) node(EL(i,j+1),1)];
    yl=[node(EL(i,j),2) node(EL(i,j+1),2)];
    plot(xl,yl);
    hold on
    end
    xl=[node(EL(i,j+1),1) node(EL(i,1),1)];
    yl=[node(EL(i,j+1),2) node(EL(i,1),2)];
    plot(xl,yl);
end
hold off
surf(nodex,nodey,RSmap(:,:,3))
%}



function [nhat_avg, t1, t2, num_count]=func_normal_avg(conn,xyz)
% NOTES/COMMMENT
% This module is calculating as follows:
% calculate Moment, and shear
% calculate bending curvature and shear curvature
%
% VARIABLE
% EL      : element matrix [IDnode1 IDnode2 IDnode3 ....]
% node    : node matrix [coord_x coordy]

num_elem = size(conn,1);
num_node = size(xyz,1);


xi_c = [-1;  1;  1; -1];
et_c = [-1; -1;  1;  1];
num_gs = size(xi_c,1);
t_ref = [1;0;0];

nhat_avg=zeros(size(xyz,1),3);
num_count=zeros(size(xyz,1),1); %node's count zero matrix
for id_elem=1:num_elem %loop for sg assign to Sg (stress element matrix)
    conn_id = conn(id_elem,:); %IDnodes on selected element
    xyz_id = xyz(conn_id,:); %get coordinate [x,y] list on selected element

    for id_gs = 1:num_gs
        s = xi_c(id_gs);
        t = et_c(id_gs);
        [N, dN_ds, dN_dt] = func_shape(s, t);
        [a1, a2, n_hat, dA] = func_basloc(dN_ds, dN_dt, xyz_id);

        n_hat_gs(id_gs,:) = n_hat;
    end

    nhat_avg(conn_id,:)=nhat_avg(conn_id,:)+n_hat_gs; % accumulating moment in the same node
    num_count(conn_id,:)=num_count(conn_id,:)+1; % nodecount of result (for averaging)
end
nhat_avg=nhat_avg./num_count; % averaging moment based on nodecount

[t1, t2]=func_t(nhat_avg,t_ref);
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

function [t1n, t2n] = func_t(n_vec, ~)
% FUNC_T Constructs Local Cartesian Basis (t1, t2, n)
% Generates two tangent vectors (t1n, t2n) orthogonal to the normal (n_vec).
% Handles the singularity where the normal aligns with global axes.

n_vec = n_vec ./ vecnorm(n_vec, 2, 2); % Ensure normal is unit
nz = n_vec(:,3);

% Initialize helper vector V
V = zeros(size(n_vec));

% Singularity check: If Normal is Z-aligned, cross with X.
% Otherwise, cross with Z.
is_vertical = (abs(nz) > 0.9);
V(is_vertical, 1) = 1;      % Global X
V(~is_vertical, 3) = 1;     % Global Z

% 2. Calculate Tangents via Cross Products
t1n = cross(n_vec, V, 2);
t1n = t1n ./ vecnorm(t1n, 2, 2);

t2n = cross(n_vec, t1n, 2);
t2n = t2n ./ vecnorm(t2n, 2, 2);
end
