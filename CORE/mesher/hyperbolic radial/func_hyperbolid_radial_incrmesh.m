% how to try the mesher
%{
clear
clc
close all
FEM.num_mesh1 = 8
FEM.num_mesh2 = 8
FEM.num_dof = 6;
FEM.fixity_code = [" ";"WY";"VXZ"; "UY";]; % AB - BC - CD - DA
FEM.L = 1;
FEM.h = 1/1000;
FEM.Lb = 0.5 * FEM.h ^ 0.5;
FEM.Lb = 6 * FEM.h ^ 0.5
[FEM, geom, bc]=trial(FEM)


figure(1);
val = bc.fixity(:,2);
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)); % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*1, val*0, val*0); % plot result

title('boundary-1', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
axis equal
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
val = geom.q_load;
hold on
trisurf(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3) ...
    , 'FaceColor', 'none' ... % Light Gray
    , 'EdgeColor', 'k' ...
    , 'LineWidth', 1 ...
    );
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val(:,1)*1, val(:,2)*1, val(:,3)*1) % plot result

title('normal_ril', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
view(128,32)
axis equal

gaptext = FEM.L/100;
xyz_label= gaptext + geom.xyz;
text(xyz_label(:,1), xyz_label(:,2), xyz_label(:,3), num2str([1:size(xyz_label,1)].'))
hold off

figure(8);
val = geom.normal_ril_nodal;
hold on
trisurf(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3) ...
    , 'FaceColor', 'none' ... % Light Gray
    , 'EdgeColor', 'k' ...
    , 'LineWidth', 1 ...
    );
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val(:,1)*1, val(:,2)*1, val(:,3)*1) % plot result

title('normal_ril', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
view(128,32)
axis equal

gaptext = FEM.L/100;
xyz_label= gaptext + geom.xyz;
text(xyz_label(:,1), xyz_label(:,2), xyz_label(:,3), num2str([1:size(xyz_label,1)].'))
hold off

%}

function [FEM,geom, bc]=trial(FEM)
% NOTES
%
% DESCRIPTION
% -------------------------------------------------------------------------
% berbentuk seperti terompet dilihat dari lingkaran besar ke kecil.
% bayangkan radius lingkaran pada plane X-Z, 
% selanjutnya lingkaran di-extrude  memanjang ke arah axis-Y
% kira-kira seperti itu bentuknya tetapi hanya 1/4 model
% pergerakan meshing ID, dimulai dari arah radial lalu arah axis-Y
%
% FIXITY ON BOUNDARY CONDITION
% -------------------------------------------------------------------------
% BC side, along middle tranverse of cylinder (U TY TZ)
% CD side, along middle longitudinal of cylinder (V TX TZ)
% DA side, along rigid diaphragm of cylinder (U V W TX TY TZ)
% AB side, along side of cylinder (W TX)
%
% DEFAULT PROPERTIES
% -------------------------------------------------------------------------
% FEM.fixity_code = ["UYZ", "VXZ", "UVWXYZ", "WX"];
% FEM.E = 2 * 10^5;
% FEM.nu = 1/3;
% FEM.kappa = 5/6;
% FEM.geom_L = 1;
% FEM.geom_R = 1;

% MESH PARAMETER
% -------------------------------------------------------------------------
L = FEM.L;
tt = pi()/2;
Lb = FEM.Lb;
num_mesh_tt = FEM.num_mesh1;
num_mesh_y = FEM.num_mesh2;
num_dof = FEM.num_dof;
num_elem_nodes = 4; % element with n-node
num_split      = 1; % divider parameter, square=1 triangle=2
num_tt    = num_mesh_tt + 1;
num_y     = num_mesh_y + 1;
num_y1    = num_mesh_y/2 + 1;
num_nodes = num_tt * num_y ;
num_elems = num_mesh_tt * num_mesh_y * num_split;
tt_list = linspace(0, pi()/2, num_tt); % theta value from 50deg to 90deg based on Nt mesh
y_list1 = linspace(-L, -L+Lb, num_y1);
y_list2 = linspace(-L+Lb, 0, num_y1);
y_list = [y_list1 y_list2(2:end)];

% start the index, will loop >> 1. radial >> 2. length-y 
tt_L = subfunc_distorted_mesh(num_mesh_tt, num_mesh_y, tt, L);

% GENERATE NODE XYZ, NODE MAP , NORMAL VECTOR, LOAD MAGNITUDE
% -------------------------------------------------------------------------
xyz   = zeros(num_nodes, 3); % preallocate
q_magn   = zeros(num_nodes, 1); % preallocate
normal_ril_nodal   = zeros(num_nodes, 3); % preallocate
for idx = 1:num_nodes
        theta = tt_L(idx,1); % radial angle
        y = tt_L(idx,2); % y component
        R = (1+y^2)^0.5; % radius (x-z plane)
        x = R * sin(theta); % x component from radius
        z = R * cos(theta); % z component from radius

        xyz(idx,:) = [x y z]; % recap the node x y z
        normal_ril_nodal(idx,:) = [x -y z]/sqrt(x^2+y^2+z^2); % normal vector
        q_magn(idx) = 1 * cos(2 * theta); % load magnitude
    
end

 node_map = reshape(1:num_nodes,num_tt, num_y);  %ID of node mapping


% GENERATE ELEMENT CONNECTIVITY
% -------------------------------------------------------------------------
conn = zeros(num_elems,num_elem_nodes); % preallocate the array
idx = 0; % start the index
for jj = 1:num_mesh_y
    for ii = 1: num_mesh_tt
        idx = idx+1; % increment index
        conn(idx,:) = [node_map(ii,jj) node_map(ii+1,jj) ...
            node_map(ii+1,jj+1) node_map(ii,jj+1)]; % element connectivity
    end
end

% Convert Nodal Normals to Element Format [num_elems x 4 x 3]
normal_ril = zeros(num_elems, num_elem_nodes, 3);
for i = 1:num_elems
    for j = 1:num_elem_nodes
        node_id = conn(i, j);  % Look up the node ID
        normal_ril(i, j, :) = normal_ril_nodal(node_id, :);
    end
end

% GENERATE BOUNDARY CONDITIONS
% -------------------------------------------------------------------------
% encode the fixity code into fixity input
fixity_map = zeros(num_tt, num_y, num_dof); % preallocate

if isfield(FEM, 'fixity_code') % check for encode input (skip if no input)
    % unpack and preallocate
    fixity_code = FEM.fixity_code; % unpack the cell array
    fixity_type = zeros(size(fixity_code,1), num_dof); % preallocate the char code
    
    % encode the fixity code
    for jj = 1:length(fixity_code) % loop for each code data
        code_row = char(fixity_code(jj)); % get the number char of each number code data
        for ii = 1:length(code_row) % loop for each  char code
            code = code_row(ii); % get the char code
            switch code % encode char code to (1 or 0)
                case 'U', fixity_type(jj,1) = 1;
                case 'V', fixity_type(jj,2) = 1;
                case 'W', fixity_type(jj,3) = 1;
                case {'X','1'}, fixity_type(jj,4) = 1;
                case {'Y','2'}, fixity_type(jj,5) = 1;
                case 'Z', fixity_type(jj,6) = 1;
            end
        end
    end

    % generate fixity map
    for idx = 1:num_dof % loop for dof number
        if fixity_type(1,idx) == 1  
            fixity_map(:, 1, idx) = fixity_type(1,idx); % side 1 (bottom width edge)
        end
        if fixity_type(2,idx) == 1
            fixity_map(end, :, idx) = fixity_type(2,idx); % side 2 (tip length edge)
        end
        if fixity_type(3,idx) == 1
            fixity_map(:, end, idx) = fixity_type(3,idx); % side 3 (top width edge)
        end
        if fixity_type(4,idx) == 1
            fixity_map(1, :, idx) = fixity_type(4,idx); % side 4 (root length edge)
        end
    end
end

% encode the fixity code (corners)
if isfield(FEM, 'corner_fixity_code')
    % unpack and preallocate
    corner_fixity_code = FEM.corner_fixity_code; % unpack the cell array
    corner_fixity_type = zeros(size(corner_fixity_code,1), num_dof); % preallocate the char code
    
    % encode the fixity code
    for jj = 1:length(corner_fixity_code) % loop for each code data
        code_row = char(corner_fixity_code(jj)); % get the number char of each number code data
        for ii = 1:length(code_row)  % loop for each  char code
            code = code_row(ii); % get the char code
            switch code % encode char code to (1 or 0)
                case 'U', corner_fixity_type(jj,1) = 1;
                case 'V', corner_fixity_type(jj,2) = 1;
                case 'W', corner_fixity_type(jj,3) = 1;
                case {'X','1'}, corner_fixity_type(jj,4) = 1;
                case {'Y','2'}, corner_fixity_type(jj,5) = 1;
                case 'Z', corner_fixity_type(jj,6) = 1;
            end
        end
    end
    % generate fixity map    
    for idx = 1:num_dof % loop for dof number
        if corner_fixity_type(1,idx) == 1
            fixity_map(1, 1, idx) = corner_fixity_type(1,idx); % point 1 
        end
        if corner_fixity_type(2,idx) == 1
            fixity_map(end, 1, idx) = corner_fixity_type(2,idx); % point-2
        end
        if corner_fixity_type(3,idx) == 1
            fixity_map(end, end, idx) = corner_fixity_type(3,idx); % point-3
        end
        if corner_fixity_type(4,idx) == 1
            fixity_map(1, end, idx) = corner_fixity_type(4,idx);  % point-4
        end
    end
end

% Flatten fixity map data to fixity array list
fixity = [node_map(:), reshape(fixity_map, [], num_dof)];

% RECAP THE RESULT
% ----------------------------------------------------------------------
FEM.num_nodes = num_nodes;
FEM.num_elems = num_elems;
geom.xyz = xyz;
geom.conn = conn;
geom.node_map = node_map;
geom.normal_ril_nodal = normal_ril_nodal;   % [num_nodes x 3] for Plotting
geom.normal_ril       = normal_ril;         % [num_elems x 4 x 3] for Solver
bc.fixity     = fixity;
bc.fixity_map = fixity_map;
bc.presc      = func_BC_style2(fixity);     % convert boundary condition style
geom.q_load = q_magn .* normal_ril_nodal;

end

function xy = subfunc_distorted_mesh(mesh_a, mesh_b, L_a, L_b)


% general parameter
% -------------------------------------------------------------------------
r_mod=1; % modifier on the ratio of the mesh increment

% x1-nodes list
% -------------------------------------------------------------------------
% dLx1=cumsum([0 1:1:mesh_a]*r_mod); % list with small mesh to large mesh
dLx1=cumsum([0 mesh_a:-1:1]*r_mod); % list with large mesh to small mesh
% dLx1=cumsum([0 ones(1,mesh_a)]*r_mod); % list with uniform mesh
dLx1=dLx1/dLx1(end); % normalize length to 1

% x2-nodes list
% -------------------------------------------------------------------------
% dLx2=cumsum([0 mesh_a:-1:1]*r_mod); % list with large mesh to small mesh
dLx2=cumsum([0 1:1:mesh_a]*r_mod); % list with small mesh to large mesh
% dLx2=cumsum([0 ones(1,mesh_a)]*r_mod); % list with uniform mesh
dLx2=dLx2/dLx2(end); % normalize length to 1

% y1-nodes list
% -------------------------------------------------------------------------
% dLy1=cumsum([0 1:1:mesh_b]*r_mod); % list with small mesh to large mesh
dLy1=cumsum([0 mesh_b:-1:1]*r_mod); % list with large mesh to small mesh
% dLy1=cumsum([0 ones(1,mesh_b)]*r_mod); % list with uniform mesh
dLy1=dLy1/dLy1(end); % normalize length to 1

% y1-nodes list
% -------------------------------------------------------------------------
% dLy2=cumsum([0 mesh_b:-1:1]*r_mod); % list with large mesh to small mesh
dLy2=cumsum([0 1:1:mesh_b]*r_mod); % list with small mesh to large mesh
% dLy2=cumsum([0 ones(1,mesh_b)]*r_mod); % list with uniform mesh
dLy2=dLy2/dLy2(end); % normalize length to 1


% node generator
% -------------------------------------------------------------------------
sz=zeros(mesh_a+1,mesh_b+1); x=sz; y=sz; z=sz; % preallocate
for j=1:mesh_b+1 % increment the mesh-b number
  for i=1:mesh_a+1 % increment the mesh-a number
    Lx1=dLx1(i)*L_a; % get the bottom-x distance
    Lx2=dLx2(i)*L_a; % get the top-x distance
    Ly1=dLy1(j)*L_b; % get the left-y distance
    Ly2=dLy2(j)*L_b; % get the right-y distance
    if j==1 % exception for bottom side node(Lx1_i,0)
      x(i,j)=Lx1;
      y(i,j)=0;
    elseif j==mesh_b+1 % exception for top side node (Lx2_i,B)
      x(i,j)=Lx2;
      y(i,j)=L_b;
    elseif i==1 % exception for left side node (0,Ly1_j)
      x(i,j)=0;
      y(i,j)=Ly1;
    elseif i==mesh_a+1 % exception for right side node (A,Ly2_j)
      x(i,j)=L_a;
      y(i,j)=Ly2;
    else % intersect the line, get the node coordinate
      x(i,j) = (Ly1 - (L_b*Lx1)/(Lx1 - Lx2))/((Ly1 - Ly2)/L_a - L_b/(Lx1 - Lx2));
      y(i,j) =(L_b*(Lx1 - (Ly1 - (L_b*Lx1)/(Lx1 - Lx2))/((Ly1 - Ly2)/L_a - L_b/(Lx1 - Lx2))))/(Lx1 - Lx2);
    end
  end
end
xy = [x(:) y(:)]; % in a node style matrix

end

