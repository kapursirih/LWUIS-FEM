%{
clear
clc
close all
FEM.num_mesh1 = 10
FEM.num_mesh2 = 4
FEM.t_ref = [1 0 0]
FEM.num_dof = 6
FEM.Lx = 10
FEM.Ly = 2
FEM.Lz = 1
FEM.fixity_code = ["";"";"";"UVWXYZ"];
FEM.corner_fixity_code = ["UVWXYZ";"";"";"UVWXYZ"];;

[geom,bc,res]=trial(FEM);

figure(1);
axis equal
val = bc.fixity(:,2);
hold on
trimesh(geom.conn,geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)); % plot result
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val*1, val*0, val*0); % plot result

title('boundary-1', 'FontWeight', 'bold', 'FontSize', 14);
xlabel('X', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Y', 'FontWeight', 'bold', 'FontSize', 12);
zlabel('Z', 'FontWeight', 'bold', 'FontSize', 12);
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
% quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val(:,1)*1, val(:,2)*1, val(:,3)*1) % plot result
% quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), val(:,1)*0.5, val(:,2)*0.5, val(:,3)*0.5) % plot result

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

function [FEM,geom,bc]=func_shell_sect_Z(FEM)% function [nodeID,node,EL,RS]=func_platsq_4n(Lx,Ly,Nx,Ny,RStype,ndof,theta)

% 1. SETTINGS & DEFAULTS
%--------------------------------------------------------------------------
% FEM.num_mesh2 = FEM.num_mesh1;
% FEM.num_mesh3 = 1;
% FEM.fixity_code = ["WY";"UY";"VX";"WX"];
% FEM.Lx = 1000;
% FEM.Ly = 500;
% FEM.h  = 100;

% theta = 0;
fixity_code = FEM.fixity_code;
corner_code = FEM.corner_fixity_code;

Lx =  FEM.Lx;
Ly =  FEM.Ly;
Lz =  FEM.Lz;

num_dof = FEM.num_dof;
num_mesh1 = FEM.num_mesh1;
num_mesh2 = FEM.num_mesh2;

num_elem_nodes = 4; %1 element = xx node
num_split = 1; % split, square=1
num_dL    = num_mesh1 + 1;
num_bl    = num_mesh2 / 4 + 1;
num_bm    = num_mesh2 / 2 + 1;
num_br    = num_mesh2 / 4 + 1;
num_b     = num_bl + num_bm + num_br -2;
num_dh    = 1;


num_nodes   = num_dL * num_b * num_dh;
num_elems   = (num_dL-1) * (num_b-1) * (num_dh) * num_split;

%% node koordinat x y
x_list = linspace(0,Lx,num_dL);

bl_y = ones(1, num_bl) * -Ly/2;
bl_z = linspace(-Lz, 0, num_bl);

bm_z = zeros(1, num_bm);
bm_y = linspace(-Ly/2, Ly/2, num_bm);

br_y = ones(1,num_br) * Ly/2;
br_z = linspace(0, Lz, num_br);

y_list = [bl_y(1:end), bm_y(2:end-1), br_y(1:end)].';
z_list = [bl_z(1:end), bm_z(2:end-1), br_z(1:end)].';

normal_sec = [repmat([0 -1 0], num_bl-1,1);
    [0 -sind(45) sind(45)]
    repmat([0 0 1],num_bm-2,1)
    [0 -sind(45) sind(45)]
    repmat([0 -1 0],num_br-1,1)];

xyz = zeros(num_nodes,3);
node_map = zeros(num_dL, num_bl);
normal_ril = zeros(num_nodes,3);

idx = 0;
for jj=1:length(y_list) % increment of each line (move aligned to y axis)
    for ii=1:length(x_list) % increment of each line (move aligned to x axis)
        idx = idx + 1;
        x = x_list(ii);
        y = y_list(jj);
        z = z_list(jj);

        normal_ril(idx,:) = normal_sec(jj,:) ;

        xyz(idx,:) = [x y z];
        node_map(ii,jj) = idx;
    end
end







% skew transformation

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
fixity_map = zeros(num_dL, num_b, num_dof);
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

if exist('corner_code', 'var')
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
end

fixity = [node_map(:) reshape(fixity_map, [], num_dof)];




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



% RECAP THE RESULT
FEM.num_nodes = num_nodes;
FEM.num_elems = num_elems;
geom.xyz = xyz;
geom.conn = conn;
geom.normal_ril_nodal = normal_ril;   % [num_nodes x 3] for Plotting
geom.normal_ril       = normal_ril_3d; % [num_elems x 4 x 3] for Solver
geom.node_map = node_map;
% geom.q_load = [zeros(num_nodes,2) ones(num_nodes,1)];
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





