%{
clear
clc
FEM.num_mesh1 = 32
FEM.num_mesh2 = 32
FEM.num_dof = 6
FEM.Lx = 1
FEM.Ly = 1
FEM.R = 1
FEM.fixity_code = ["WY";"UY";"VX";"WX"];
[geom,bc,res]=trial(FEM)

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
val = geom.normal_ril;
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val(:,1)*1, val(:,2)*1, val(:,3)*1) % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val(:,1)*0.5, val(:,2)*0.5, val(:,3)*0.5) % plot result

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

function [geom,bc,res]=func_shell_square_spherical_4n(FEM)% function [nodeID,node,EL,RS]=func_platsq_4n(Lx,Ly,Nx,Ny,RStype,ndof,theta)

% 1. SETTINGS & DEFAULTS
%--------------------------------------------------------------------------
% FEM.num_mesh2 = FEM.num_mesh1;
% FEM.num_mesh3 = 1;
% FEM.fixity_code = ["WY";"UY";"VX";"WX"];
% FEM.Lx = 1000;
% FEM.Ly = 500;
% FEM.h  = 100;

theta = 0;
fixity_code = FEM.fixity_code;
corner_code = FEM.corner_fixity_code;
L =  FEM.L;
R = FEM.R;
num_dof = FEM.num_dof;
num_mesh1 = FEM.num_mesh1;
num_mesh2 = FEM.num_mesh2;
num_mesh3 = 1;
t_ref = FEM.t_ref;

num_elem_nodes = 4; %1 element = xx node
num_split = 1; % split, square=1
num_x    = num_mesh1+1;
num_y    = num_mesh2+1;
num_z    = num_mesh3;
num_nodes   = num_x * num_y * num_z;
num_elems   = (num_x-1) * (num_y-1) * (num_z-1) * num_split;

%% node koordinat x y
x_list = linspace(-L/2, 0, num_x);
y_list = linspace(-L/2, 0, num_y);
z_list = linspace(0,0,num_z);
xyz = zeros(num_nodes,3);
node_map = zeros(num_x, num_y, num_z);
normal_ril = zeros(num_nodes,3);

% Check if R is effectively infinite
isFlat = isinf(R) || R > 1e8;

idx = 0;
for kk=1:length(z_list)
    for jj=1:length(y_list) % increment of each line (move aligned to y axis)
        for ii=1:length(x_list) % increment of each line (move aligned to x axis)
            idx = idx + 1;
            x = x_list(ii);
            y = y_list(jj);

            if isFlat
                z = 0;
                normal_ril(idx,:) = [0 0 1];
            else
                z = sqrt(R^2 - x^2 - y^2)  ;
                normal_ril(idx,:) = [x y z] / R ;
            end

            xyz(idx,:) = [x y z];
            node_map(ii,jj,kk) = idx;
        end
    end
end

% skew transformation

if theta ~= 0
    ky=cos(theta); ks=tan(theta);
    T_shear = [1 ks 0
        0 1  0
        0 0  1];
    T_scale = [1 0  0
        0 ky 0
        0 0  1];
    T_skew= T_shear * T_scale;
    xyz= xyz * T_skew.';
end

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

% ENCODE THE FIXITY CODE
% AB - BC - CD - DA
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
            case {'X','1'}
                fixity_type(jj,4) = 1;
            case {'Y','2'}
                fixity_type(jj,5) = 1;
            case 'Z'
                fixity_type(jj,6) = 1;
        end
    end
end

% GENERATE FIXITY
fixity_map = zeros(num_x, num_y, num_dof);
for idx=1:num_dof
    if fixity_type(1,idx) == 1
        fixity_map(:,1,idx) = fixity_type(1,idx); % bottom
    end
    if fixity_type(2,idx) == 1
        fixity_map(end,:,idx) = fixity_type(2,idx); % right
    end
    if fixity_type(3,idx) == 1
        fixity_map(:,end,idx) = fixity_type(3,idx); % up
    end
    if fixity_type(4,idx)==1
        fixity_map(1,:,idx) = fixity_type(4,idx); % left
    end
end


% ENCODE THE FIXITY CODE ON THE CORNER
% A - B - C - D
corner_type = zeros(size(corner_code,1),num_dof);
for jj=1: length(corner_code)
    code_row = char(corner_code(jj));
    for ii=1: length(code_row)
        code = code_row(ii);
        switch code
            case 'U'
                corner_type(jj,1) = 1;
            case 'V'
                corner_type(jj,2) = 1;
            case 'W'
                corner_type(jj,3) = 1;
            case {'X','1'}
                corner_type(jj,4) = 1;
            case {'Y','2'}
                corner_type(jj,5) = 1;
            case 'Z'
                corner_type(jj,6) = 1;
        end
    end
end

% GENERATE FIXITY
for idx=1:num_dof
    if corner_type(1,idx) == 1
        fixity_map(1,1,idx) = corner_type(1,idx); % bottom
    end
    if corner_type(2,idx) == 1
        fixity_map(end,1,idx) = corner_type(2,idx); % right
    end
    if corner_type(3,idx) == 1
        fixity_map(end,end,idx) = corner_type(3,idx); % up
    end
    if corner_type(4,idx)==1
        fixity_map(1,end,idx) = corner_type(4,idx); % left
    end
end

fixity = [node_map(:) reshape(fixity_map, [], num_dof)];

[t1_vec, t2_vec] = func_t(normal_ril, t_ref);


% 7. RESULTS PREP (res)
%----------------------------------------------------------------------
res.ID(1)=func_IDloc(node_map,'1');
res.ID(2)=func_IDloc(node_map,'2');
res.ID(3)=func_IDloc(node_map,'3');
res.ID(4)=func_IDloc(node_map,'4');


% RECAP THE RESULT
geom.R = FEM.R;
geom.L = FEM.L;
geom.xyz = xyz;
geom.conn = conn;
geom.normal_ril = normal_ril;
geom.normal_avg = func_normal_avg(conn,xyz);
geom.node_map = node_map;
geom.t1_vec = t1_vec;
geom.t2_vec = t2_vec;
geom.t_ref = t_ref;
geom.q_load = [zeros(num_nodes,2) ones(num_nodes,1)];

bc.presc = func_BC_style2(fixity); % convert boundary condition style
bc.fixity = fixity;
bc.fixity_map = fixity_map;

% MISC.
% edge_nodes{1,:} = node_map(:, 1);       % Bottom (Row 1)
% edge_nodes{2,:} = node_map(end, :);   % Right (Last Col)
% edge_nodes{3,:} = node_map(:, end);     % Top (Last Row)
% edge_nodes{4,:} = node_map(1, :);     % Left (First Col)

% corner_nodes(1) = node_map(1, 1);       % Bottom (Row 1)
% corner_nodes(2) = node_map(end, 1);   % Right (Last Col)
% corner_nodes(3) = node_map(end, end);     % Top (Last Row)
% corner_nodes(4) = node_map(1, end);     % Left (First Col)


end

function [nhat_avg, num_count]=func_normal_avg(conn,xyz)
% NOTES/COMMMENT
% This module is calculating as follows:
% calculate Moment, and shear
% calculate bending curvature and shear curvature
%
% VARIABLE
% EL      : element matrix [IDnode1 IDnode2 IDnode3 ....]
% node    : node matrix [coord_x coordy]

num_elem = size(conn,1);
% num_node = size(xyz,1);


xi_c = [-1;  1;  1; -1];
et_c = [-1; -1;  1;  1];
num_gs = size(xi_c,1);
n_hat_gs = zeros(4,3);
nhat_avg=zeros(size(xyz,1),3);
num_count=zeros(size(xyz,1),1); %node's count zero matrix
for id_elem=1:num_elem %loop for sg assign to Sg (stress element matrix)
    conn_id = conn(id_elem,:); %IDnodes on selected element
    xyz_id = xyz(conn_id,:); %get coordinate [x,y] list on selected element

    for id_gs = 1:num_gs
        s = xi_c(id_gs);
        t = et_c(id_gs);
        [~, dN_ds, dN_dt] = func_shape(s, t);
        [~, ~, n_hat, ~] = func_basloc(dN_ds, dN_dt, xyz_id);

        n_hat_gs(id_gs,:) = n_hat;
    end

    nhat_avg(conn_id,:)=nhat_avg(conn_id,:)+n_hat_gs; % accumulating moment in the same node
    num_count(conn_id,:)=num_count(conn_id,:)+1; % nodecount of result (for averaging)
end
nhat_avg=nhat_avg./num_count; % averaging moment based on nodecount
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

