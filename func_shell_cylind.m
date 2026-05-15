%{
clear
clc
close all
FEM.R = 10;
FEM.L = 1;
FEM.h = 1;
FEM.R = 10;
FEM.q = 0.1 * FEM.h^3;
FEM.num_dof = 6;
FEM.num_mesh1 = 1;
FEM.num_mesh2 = 16;

% structure boundary
switch FEM.num_dof
    case 6
        FEM.fixity_code = ["";"";"UVWXYZ";""];
    case 5
        FEM.fixity_code = ["";"";"UVW12";""];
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

function [FEM, geom, bc]=func_shell_cylind(FEM)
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

% ASSIGN STRUCTURE ARRAY TO VARIABLE
num_mesh_L = FEM.num_mesh1;
num_mesh_tt = FEM.num_mesh2;
L = FEM.L;
R = FEM.R;


% DEFAULT PARAMETER OF GENERATOR
num_elem_nodes = 4; % element with n-node
num_split      = 1; % divider parameter, square=1 triangle=2
num_h          = 1;
num_tt    = num_mesh_tt + 1;
num_L     = num_mesh_L + 1;
num_nodes = num_tt * num_L * num_h;
num_elems = num_mesh_tt * num_mesh_L * num_h * num_split;

L_list    = linspace(0, L, num_L);
theta_list = linspace(pi()/2, 0, num_tt); % theta value from 50deg to 90deg based on Nt mesh

% GENERATE NODE COORDINATE
xyz   = zeros(num_nodes, 3);
load_magn   = zeros(num_nodes, 1);
normal_ril   = zeros(num_nodes, 3);
node_map = zeros(num_L, num_tt);
idx = 0;
for jj = 1:num_tt
    for ii = 1:num_L
        % generate on length dir, then on angle dir.
        idx = idx + 1;
        theta = theta_list(jj);
        L = L_list(ii);
        xyz(idx,:) = [L R*sin(theta) R*cos(theta)];
        normal_ril(idx,:) = [0 sin(theta) cos(theta)];
        node_map(ii,jj)  = idx;

        load_magn(idx) = 1 * cos(2 * theta);

    end
end

% GENERATE ELEMENT CONNECTIVITY
conn = zeros(num_elems,num_elem_nodes);
idx = 0;
for jj = 1:num_mesh_tt
    for ii = 1: num_mesh_L
        idx = idx+1;
        conn(idx,:) = [node_map(ii,jj) node_map(ii+1,jj) node_map(ii+1,jj+1) node_map(ii,jj+1)];
    end
end
conn = fliplr(conn);


% -------------------------------------------------------------------------
% CONVERT NORMAL_RIL TO [num_elems x 4 x 3] FORMAT
% -------------------------------------------------------------------------
normal_ril_3d = zeros(num_elems, 4, 3);

for i = 1:num_elems
    for j = 1:4
        % Look up the global node ID for this element's corner
        global_node_id = conn(i, j);

        % Assign the 1x3 vector to this specific slice
        normal_ril_3d(i, j, :) = normal_ril(global_node_id, :);
    end
end

% ENCODE THE FIXITY CODE
% CD - DA - AB - BC
fixity_code = FEM.fixity_code;
num_dof = FEM.num_dof;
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
fixity_map = zeros(num_L, num_tt, num_dof);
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
if isfield(FEM, 'corner_fixity_code')
    corner_code = FEM.corner_fixity_code;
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
end

fixity = [node_map(:) reshape(fixity_map, [], num_dof)];

% RECAP THE RESULT
FEM.num_nodes = num_nodes;
FEM.num_elems = num_elems;

geom.xyz = xyz;
geom.conn = conn;
geom.node_map = node_map;
geom.normal_ril_nodal = normal_ril;   % [num_nodes x 3] for Plotting
geom.normal_ril       = normal_ril_3d; % [num_elems x 4 x 3] for Solver
geom.q_load = load_magn .* normal_ril;

bc.presc = func_BC_style2(fixity); % convert boundary condition style
bc.fixity = fixity;
bc.fixity_map = fixity_map;

end


