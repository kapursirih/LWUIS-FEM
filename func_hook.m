%{
clear
clc
close all

% 2. GEOMETRY PARAMETERS (The "Hook" Shape)
FEM.num_dof = 6;

FEM.R1  = 14;
FEM.R2  = 46;
FEM.b   = 20;
FEM.alp = 60 * (pi/180);
FEM.num_mesh1 = 4;
FEM.num_mesh2 = 32;

% structure boundary
switch FEM.num_dof
    case 6
        FEM.fixity_code = ["UVWXYZ";"";"";""];
    case 5
        FEM.fixity_code = ["UVW12";"";"";""];
end
[FEM,geom,bc]=trial(FEM)


figure(1);;
val = bc.fixity(:,2);
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)); % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*1, val*0, val*0); % plot result

title('boundary-1', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
axis equal
axis tight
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
axis tight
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
axis tight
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
axis tight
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
axis tight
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
axis tight
hold off

figure(7);
val = geom.normal_ril_nodal;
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
axis tight
hold off

% gap=1/100*FEM.R
% plot_normal=quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3),geom.normal_ril(:,1),geom.normal_ril(:,2),geom.normal_ril(:,3)) % plot result

% text(geom.xyz(:,1)+gap,geom.xyz(:,2)+gap,geom.xyz(:,2)*0+gap,num2str([1:size(geom.xyz,1)].'))

% --- ADDED LABELS HERE ---


%}

function [FEM, geom, bc]=func_hook(FEM)
% NOTES
%
% GLOBAL BASE COORDINATE:
% x searah L silinder, y arah samping silinder, z arah vertical
%
% FIXITY ON BOUNDARY CONDITION:
% BC side, along middle tranverse of cylinder (U TY TZ)
% CD side, along middle longitudinal of cylinder (V TX TZ)
% DA side, along rigid diaphragm of cylinder (U V W TX TY TZ)
% AB side, along side of cylinder (W TX)
%
% DEFAULT CASE INPUT
% FEM.fixity_code = ["UYZ", "VXZ", "UVWXYZ", "WX"];
% FEM.E = 2 * 10^5;
% FEM.nu = 1/3;
% FEM.kappa = 5/6;
% FEM.geom_L = 1;
% FEM.geom_R = 1;

R1 = FEM.R1;
R2 = FEM.R2;
b = FEM.b;
alp = FEM.alp;


% ASSIGN STRUCTURE ARRAY TO VARIABLE
num_dof = FEM.num_dof;
num_mesh_z = FEM.num_mesh1;
num_mesh_arc = FEM.num_mesh2;
num_mesh_arc1 = 0.5 * FEM.num_mesh2;
num_mesh_arc2 = 0.5 * FEM.num_mesh2;

% DEFAULT PARAMETER OF GENERATOR
num_elem_nodes = 4; % element with n-node
num_split      = 1; % divider parameter, square=1 triangle=2

num_node_arc1 = num_mesh_arc1 + 1;
num_node_arc2 = num_mesh_arc2 + 1;
num_node_arc    = num_mesh_arc1 + num_mesh_arc2 +1;
num_node_z    = num_mesh_z + 1;
num_nodes   = num_node_arc * num_node_z;
num_elems   = (num_mesh_arc1 + num_mesh_arc2) * (num_mesh_z) * num_split;

% Generate Profile Curves (X, Y)
tht1 = linspace(0, -alp, num_node_arc1); % array of angle-1 (from x-axis)
x1   = -R1 * sin(tht1); % coordinate-x on first angle
y1   =  R1 * cos(tht1); % coordinate-y  on first angle

xb   = (R1 + R2) * sin(alp); % center point-x of second angle radius
yb   = (R1 + R2) * cos(alp); % center point-y  of second angle radius

tht2 = linspace(-alp, pi()/2, num_node_arc2); % array of angle-2 (from x-axis)
x2   = xb + R2 * sin(tht2); % coordinate-x on second angle
y2   = yb - R2 * cos(tht2); % coordinate-y on second angle

x_profile    = [x1 x2(2:end)]; % combine node coordinate-x by angle-1 and angle-2
y_profile    = [y1 y2(2:end)]; % combine node coordinate-y by angle-1 and angle-2
z_profile    = linspace(b/2,-b/2,num_node_z); % z range from -b/2 to b/2
tht_profile  = [tht1 tht2(2:end)]; % combine angle (fromm x-axis) by angle-1 and angle-2

% GENERATE NODE COORDINATE
% the first on z direction first [from z=b/2 to z=-b/2],
% the second on arc direction [from arc support to arc tip]
xyz   = zeros(num_nodes, 3);
normal_ril_nodal   = zeros(num_nodes, 3);
node_map = zeros(num_node_z, num_node_arc);
idx = 0;
for jj = 1:num_node_arc
    for ii = 1:num_node_z
        % generate on length dir, then on angle dir.
        idx = idx + 1;
        xyz(idx,:) = [x_profile(jj) y_profile(jj) z_profile(ii)];
        normal_ril_nodal(idx,:) = [-sin(tht_profile(jj)) cos(tht_profile(jj)) 0];
        node_map(ii,jj)  = idx;
    end
end

% GENERATE ELEMENT CONNECTIVITY A-B-C-D
conn = zeros(num_elems,num_elem_nodes);
idx = 0;
for jj = 1:num_mesh_arc
    for ii = 1: num_mesh_z
        idx = idx+1;
        conn(idx,:) = [node_map(ii,jj) node_map(ii+1,jj) node_map(ii+1,jj+1) node_map(ii,jj+1)];
    end
end

% CONVERT NORMAL_RIL TO [num_elems x 4 x 3] FORMAT
normal_ril = zeros(num_elems, num_elem_nodes, 3);
for i = 1:num_elems
    for j = 1:num_elem_nodes
        node_id = conn(i, j);  % Look up the node ID of element connectivity
        normal_ril(i, j, :) = normal_ril_nodal(node_id, :); % Assign the data
    end
end


fixity_map = zeros(num_node_z, num_node_arc, num_dof);

% GENERATE FIXITY
% side 1 : side of cantilever support [z=b/2 to z=-b/2]
% side 2 : side of arc direction on z = 0 [arc support to arc tip]
% side 3 : side of cantilever tip [z=-b/2 to z=b/2]
% side 4 : side of arc direction on z = b [arc tip to arc support]

% CORNER FIXITY
% corner A : [arc support, z=0]
% corner B
% side 3 : side of cantilever tip
% side 4 : side of arc direction on z = b


% ENCODE THE FIXITY CODE "XYZ12"
if isfield(FEM, 'fixity_code')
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
                case {'X','1'}
                    fixity_type(jj,4) = 1;
                case {'Y','2'}
                    fixity_type(jj,5) = 1;
                case 'Z'
                    fixity_type(jj,6) = 1;
            end
        end
    end

    % SIDE FIXITY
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
end

% ENCODE THE FIXITY CODE ON THE CORNER
if isfield(FEM, 'corner_fixity_code')
    corner_fixity_code = FEM.corner_fixity_code;
    corner_fixity_type = zeros(size(corner_fixity_code,1),num_dof);
    for jj=1: length(corner_fixity_code)
        code_row = char(corner_fixity_code(jj));
        for ii=1: length(code_row)
            code = code_row(ii);
            switch code
                case 'U'
                    corner_fixity_type(jj,1) = 1;
                case 'V'
                    corner_fixity_type(jj,2) = 1;
                case 'W'
                    corner_fixity_type(jj,3) = 1;
                case {'X','1'}
                    corner_fixity_type(jj,4) = 1;
                case {'Y','2'}
                    corner_fixity_type(jj,5) = 1;
                case 'Z'
                    corner_fixity_type(jj,6) = 1;
            end
        end
    end

    for idx=1:num_dof
        if corner_fixity_type(1,idx) == 1
            fixity_map(1,1,idx) = corner_fixity_type(1,idx); % bottom
        end
        if corner_fixity_type(2,idx) == 1
            fixity_map(end,1,idx) = corner_fixity_type(2,idx); % right
        end
        if corner_fixity_type(3,idx) == 1
            fixity_map(end,end,idx) = corner_fixity_type(3,idx); % up
        end
        if corner_fixity_type(4,idx)==1
            fixity_map(1,end,idx) = corner_fixity_type(4,idx); % left
        end
    end
end

fixity = [node_map(:) reshape(fixity_map, [], num_dof)];

% RECAP THE RESULT
FEM.num_nodes = num_nodes;
FEM.num_elems = num_elems;
geom.xyz = xyz;
geom.conn = conn;
geom.node_map = node_map;
geom.normal_ril_nodal = normal_ril_nodal;   % [num_nodes x 3] for Plotting
geom.normal_ril       = normal_ril; % [num_elems x 4 x 3] for Solver
bc.fixity = fixity;
bc.fixity_map = fixity_map;
bc.presc = func_BC_style2(fixity); % convert boundary condition style
end


