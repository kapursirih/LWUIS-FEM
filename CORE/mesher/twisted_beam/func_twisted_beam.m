%{
% =========================================================================
% SAMPLE TRIAL RUN
% =========================================================================
clear; clc; close all;

% 1. Setup FEM Input Structure
FEM.b = 1.1;             % Width of the plate
FEM.L = 12;              % Length of the plate
FEM.num_mesh1 = 12;      % Number of elements along Length (theta direction)
FEM.num_mesh2 = 2;       % Number of elements along Width (s direction)
FEM.num_dof = 6;         % Degrees of Freedom per node

% Boundary Condition (Side 1, 2, 3, 4)
% Usually for twisted beams, Side 4 (root) is fully clamped (UVWXYZ)
FEM.fixity_code = [""; ""; ""; "UVWXYZ"]; 

% 2. Run the Mesher
[FEM, geom, bc] = func(FEM);

% 3. Plot the Mesh and Normals
figure('Name', 'Twisted Beam Mesh Verification', 'Color', 'w');
% Plot the Q4 Elements
patch('Faces', geom.conn, 'Vertices', geom.xyz, ...
      'FaceColor', [0.8 0.9 1], 'EdgeColor', 'b', 'FaceAlpha', 0.8);
hold on;
% Plot the Real Nodal Normals
quiver3(geom.xyz(:,1), geom.xyz(:,2), geom.xyz(:,3), ...
        geom.normal_real_nodal(:,1), geom.normal_real_nodal(:,2), geom.normal_real_nodal(:,3), ...
        1.5, 'r', 'LineWidth', 1.5);
axis equal; grid on; view(3);
xlabel('X'); ylabel('Y'); zlabel('Z');
title('Twisted Beam (0 to 90 degrees)');
hold off;
%}

function [FEM, geom, bc] = func_twisted_beam(FEM)
% FUNC_PLATSQ_4N_TWIST_R2 Generates a 90-degree twisted beam mesh
% 
% Inputs (via FEM struct):
%   FEM.b           : Width of the beam (x-direction local)
%   FEM.L           : Length of the beam (y-direction local)
%   FEM.num_mesh1   : Mesh segmentation along length (theta direction)
%   FEM.num_mesh2   : Mesh segmentation along width (s direction)
%   FEM.num_dof     : Number of degrees of freedom per node
%   FEM.fixity_code : [4x1 string] Boundary conditions for sides (Side 1, 2, 3, 4)
%
% Outputs:
%   FEM  : Updated structure with num_nodes and num_elems
%   geom : Structure containing xyz, conn, node_map, and normal_real vectors
%   bc   : Structure containing assembled fixity matrices
% =========================================================================

% Extract variables from FEM struct
b = FEM.b;
L = FEM.L; % [FIXED] L was missing!
num_dof = FEM.num_dof;
num_mesh_L = FEM.num_mesh1;
num_mesh_b = FEM.num_mesh2;

num_elem_nodes = 4; % element with n-node
num_split = 1; % split, square=1 triangle=2

num_nodes_L = num_mesh_L + 1; % Nodes per side of the length
num_nodes_b = num_mesh_b + 1; % Nodes per side of the width
num_nodes      = num_nodes_L * num_nodes_b;
num_elems      = num_mesh_L * num_mesh_b * num_split;

theta_start = 0; % angle section from Z axis (on clamped)
theta_end = pi()/2; % angle section from Z axis (on tip)
theta_list = linspace(theta_start, theta_end, num_nodes_L); % theta list on each section

s_start = -0.5*b;
s_end = 0.5*b;
s_list = linspace(s_start, s_end, num_nodes_b); % width position list on 1 section

% generate for node
% X: beam lateral dir., Y: beam long dir., Z: vertical dir.
idx = 0;
xyz = zeros(num_nodes,3);
normal_real_nodal = zeros(num_nodes,3);

for jj = 1:num_nodes_b
    for ii = 1:num_nodes_L
        idx = idx+1;
        theta = theta_list(ii);
        s = s_list(jj);
        
        coord_x = s * sin(theta);
        coord_y = 2 * L * theta / pi();
        coord_z = s * cos(theta);
        xyz(idx,:) = [coord_x, coord_y, coord_z];
        
        n_x = -2 * L / pi() * cos(theta);
        n_y =  s;
        n_z =  2 * L / pi() * sin(theta);
        n_L = ((2 * L / pi())^2 + s^2)^0.5;
        normal_real_nodal(idx, :) = [n_x, n_y, n_z] / n_L;
    end
end

node_map = reshape(1:num_nodes, num_nodes_L, num_nodes_b);

% generate element
conn=zeros(num_elems, num_elem_nodes);
idx = 0;
for jj = 1:num_mesh_b
    for ii = 1:num_mesh_L
        idx = idx + 1;
        conn(idx,:) = [node_map(ii,jj) node_map(ii+1,jj) node_map(ii+1,jj+1) node_map(ii,jj+1)];
    end
end

% Convert Nodal Normals to Element Format [num_elems x 4 x 3]
normal_real = zeros(num_elems, num_elem_nodes, 3);
for i = 1:num_elems
    for j = 1:num_elem_nodes
        node_id = conn(i, j);  
        normal_real(i, j, :) = normal_real_nodal(node_id, :);
    end
end

% =========================================================================
% BOUNDARY CONDITIONS GENERATION
% =========================================================================

% [FIXED] Changed num_nodes_side to num_nodes_L and num_nodes_b
fixity_map = zeros(num_nodes_L, num_nodes_b, num_dof); 

% ENCODE THE FIXITY CODE "XYZ12" FOR SIDES
if isfield(FEM, 'fixity_code')
    fixity_code = FEM.fixity_code;
    fixity_type = zeros(size(fixity_code,1), num_dof);
    for jj = 1:length(fixity_code)
        code_row = char(fixity_code(jj));
        for ii = 1:length(code_row)
            code = code_row(ii);
            switch code
                case 'U', fixity_type(jj,1) = 1;
                case 'V', fixity_type(jj,2) = 1;
                case 'W', fixity_type(jj,3) = 1;
                case {'X','1'}, fixity_type(jj,4) = 1;
                case {'Y','2'}, fixity_type(jj,5) = 1;
                case 'Z', fixity_type(jj,6) = 1;
            end
        end
    end
    
    % Assign to fixity_map based on grid dimensions
    for idx = 1:num_dof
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

% ENCODE THE FIXITY CODE FOR CORNERS
if isfield(FEM, 'corner_fixity_code')
    corner_fixity_code = FEM.corner_fixity_code;
    corner_fixity_type = zeros(size(corner_fixity_code,1), num_dof);
    for jj = 1:length(corner_fixity_code)
        code_row = char(corner_fixity_code(jj));
        for ii = 1:length(code_row)
            code = code_row(ii);
            switch code
                case 'U', corner_fixity_type(jj,1) = 1;
                case 'V', corner_fixity_type(jj,2) = 1;
                case 'W', corner_fixity_type(jj,3) = 1;
                case {'X','1'}, corner_fixity_type(jj,4) = 1;
                case {'Y','2'}, corner_fixity_type(jj,5) = 1;
                case 'Z', corner_fixity_type(jj,6) = 1;
            end
        end
    end
    
    for idx = 1:num_dof
        if corner_fixity_type(1,idx) == 1
            fixity_map(1, 1, idx) = corner_fixity_type(1,idx); 
        end
        if corner_fixity_type(2,idx) == 1
            fixity_map(end, 1, idx) = corner_fixity_type(2,idx); 
        end
        if corner_fixity_type(3,idx) == 1
            fixity_map(end, end, idx) = corner_fixity_type(3,idx); 
        end
        if corner_fixity_type(4,idx) == 1
            fixity_map(1, end, idx) = corner_fixity_type(4,idx); 
        end
    end
end

% Flatten map into standard list
fixity = [node_map(:), reshape(fixity_map, [], num_dof)];

% =========================================================================
% RECAP THE RESULT
% =========================================================================
FEM.num_nodes = num_nodes;
FEM.num_elems = num_elems;
geom.xyz = xyz;
geom.conn = conn;
geom.node_map = node_map;

% The 'n_ril' variable ensures it seamlessly integrates with your new normal engine
geom.normal_real = normal_real;             % [num_elems x 4 x 3] Exact Analytical
geom.normal_real_nodal = normal_real_nodal; % [num_nodes x 3] For Plotting only

bc.fixity     = fixity;
bc.fixity_map = fixity_map;

% Check if func_BC_style2 exists before calling to prevent crashing in standalone test
if exist('func_BC_style2', 'file') == 2
    bc.presc = func_BC_style2(fixity); 
else
    bc.presc = []; % Safe fallback if func_BC_style2 is in another folder
end

end