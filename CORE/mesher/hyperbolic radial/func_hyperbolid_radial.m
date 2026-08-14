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

function [FEM,geom, bc]=func_hyperbolid_radial(FEM)
% NOTES
%
% DESCRIPTION
% -------------------------------------------------------------------------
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
Lb = FEM.Lb;
num_mesh_tt = FEM.num_mesh1;
num_mesh_y = FEM.num_mesh2;
graded_ratio = 1/2;
num_dof = FEM.num_dof;
num_elem_nodes = 4; % element with n-node
num_split      = 1; % divider parameter, square=1 triangle=2
num_tt    = num_mesh_tt + 1;
num_y     = num_mesh_y + 1;
num_y1    = num_mesh_y * graded_ratio + 1;
num_y2    = num_y - num_y1 + 1;
num_nodes = num_tt * num_y ;
num_elems = num_mesh_tt * num_mesh_y * num_split;
tt_list = linspace(0, pi()/2, num_tt); % theta value from 50deg to 90deg based on Nt mesh
y_list1 = linspace(-L, -L+Lb, num_y1);
y_list2 = linspace(-L+Lb, 0, num_y2);
y_list = [y_list1 y_list2(2:end)];

% GENERATE NODE XYZ, NODE MAP , NORMAL VECTOR, LOAD MAGNITUDE
% -------------------------------------------------------------------------
xyz   = zeros(num_nodes, 3); % preallocate
q_magn   = zeros(num_nodes, 1); % preallocate
normal_ril_nodal   = zeros(num_nodes, 3); % preallocate
node_map = zeros(num_tt, num_y); % preallocate
idx = 0; % start the index, will loop >> 1. radial >> 2. length-y 
for jj = 1:num_y
    for ii = 1:num_tt % generate on angle, then on length
        idx = idx + 1; % increment index
        theta = tt_list(ii); % radial angle
        y = y_list (jj); % y component
        R = (1+y^2)^0.5; % radius (x-z plane)
        x = R * sin(theta); % x component from radius
        z = R * cos(theta); % z component from radius

        xyz(idx,:) = [x y z]; % recap the node x y z
        node_map(ii,jj)  = idx; % node map
        normal_ril_nodal(idx,:) = [x -y z]/sqrt(x^2+y^2+z^2); % normal vector
        q_magn(idx) = 1 * cos(2 * theta); % load magnitude
    end
end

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
