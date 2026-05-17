%==========================================================================
% FOR TESTING FUNCTION (Example Usage)
%==========================================================================
%{
clear; clc; close all;

% 1. Setup FEM Parameters
FEM.a = 10;
FEM.b = 10;
FEM.num_mesh = 8;
FEM.num_dof  = 6; % 6 Degrees of Freedom per node

% 2. Setup Boundary Conditions (Fixity Codes)
% Order: {Side 1 (Bottom); Side 2 (Right); Side 3 (Top); Side 4 (Left)}
% Example: Clamp Side 1 (All DOFs fixed), leave everything else free
FEM.fixity_code = {'UVWXYZ'; ''; ''; ''}; 

% Optional: Corner Fixities
% Order: {Corner 1 (Bottom-Left); Corner 2 (Bottom-Right); Corner 3 (Top-Right); Corner 4 (Top-Left)}
FEM.corner_fixity_code = {''; ''; ''; ''};

% 3. Generate Geometry
[FEM, geom, bc] = func(FEM);

% 4. Plotting
figure('Name', 'Hyperbolic Paraboloid Mesh', 'Color', 'w');
% Plot the shell elements
trisurf(geom.conn, geom.xyz(:,1), geom.xyz(:,2), geom.xyz(:,3), ...
    'FaceAlpha', 0.8, 'EdgeColor', 'k', 'FaceColor', 'c');
hold on;

% Plot the exact analytical normal vectors
quiver3(geom.xyz(:,1), geom.xyz(:,2), geom.xyz(:,3), ...
    geom.normal_ril_nodal(:,1), geom.normal_ril_nodal(:,2), geom.normal_ril_nodal(:,3), ...
    0.5, 'r', 'LineWidth', 1.5);

axis equal;
xlabel('X'); ylabel('Y'); zlabel('Z');
title(sprintf('Hyperbolic Paraboloid Mesh (%dx%d)', FEM.num_mesh, FEM.num_mesh));
view(3);
hold off;
%}

function [FEM, geom, bc] = func(FEM)
% FUNC_HYPERBOL_SQUARE Generates mesh, normals, and fixity for a 
% hyperbolic paraboloid shell over a square planform [-a, a] x [-a, a].

    % Extract variables from FEM struct
    a = FEM.a;
    b = FEM.b;
    num_mesh = FEM.num_mesh;
    num_dof  = FEM.num_dof; % [FIX]: Extracted from FEM
    
    num_elem_nodes = 4; % element with n-node (Quadrilateral)
    num_split      = 1; % divider parameter, square=1 triangle=2
    
    num_nodes_side = num_mesh + 1; % Nodes per side of the square
    num_nodes      = num_nodes_side * num_nodes_side;
    num_elems      = num_mesh * num_mesh * num_split;
    
    % Analytical Functions for Z-coordinate and Normal Vectors
    z = @(x,y) b/a^2.*x.*y;
    n = @(x,y) [-y, -x, (a^2./b).*x.^0] ./ (x.^2 + y.^2 + (a.^2./b).^2).^0.5;
    
    % Generate Meshgrid
    [y_map, x_map] = meshgrid(linspace(-a, a, num_nodes_side));
    z_map = z(x_map(:), y_map(:));
    
    % Nodal Coordinates and Exact Normals
    xyz = [x_map(:), y_map(:), z_map(:)];
    normal_real_nodal = n(x_map(:), y_map(:));
    
    % Connectivity (conn)
    node_map = reshape(1:size(xyz,1), num_nodes_side, num_nodes_side);
    conn = zeros(num_elems, num_elem_nodes);
    idx = 0;
    for jj = 1:num_mesh
        for ii = 1:num_mesh
            idx = idx + 1;
            conn(idx,:) = [node_map(ii,jj), node_map(ii+1,jj), node_map(ii+1,jj+1), node_map(ii,jj+1)];
        end
    end
    
    % Convert Nodal Normals to Element Format [num_elems x 4 x 3]
    normal_real = zeros(num_elems, num_elem_nodes, 3);
    for i = 1:num_elems
        for j = 1:num_elem_nodes
            node_id = conn(i, j);  % Look up the node ID
            normal_real(i, j, :) = normal_real_nodal(node_id, :);
        end
    end
    
    % =========================================================================
    % BOUNDARY CONDITIONS GENERATION
    % =========================================================================
    % [FIX]: Replaced undefined arc/z variables with num_nodes_side
    fixity_map = zeros(num_nodes_side, num_nodes_side, num_dof);
    
    % SIDE DEFINITIONS:
    % side 1 : Bottom (y = -a)
    % side 2 : Right  (x = +a)
    % side 3 : Top    (y = +a)
    % side 4 : Left   (x = -a)
    
    % ENCODE THE FIXITY CODE "XYZ12" FOR SIDES
    if isfield(FEM, 'fixity_code')
        fixity_code = FEM.fixity_code;
        fixity_type = zeros(size(fixity_code,1), num_dof);
        
        for jj = 1:length(fixity_code)
            code_row = char(fixity_code(jj));
            for ii = 1:length(code_row)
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
        
        % Assign to fixity_map
        for idx = 1:num_dof
            if fixity_type(1,idx) == 1
                fixity_map(:, 1, idx) = fixity_type(1,idx); % side 1 (bottom)
            end
            if fixity_type(2,idx) == 1
                fixity_map(end, :, idx) = fixity_type(2,idx); % side 2 (right)
            end
            if fixity_type(3,idx) == 1
                fixity_map(:, end, idx) = fixity_type(3,idx); % side 3 (up)
            end
            if fixity_type(4,idx) == 1
                fixity_map(1, :, idx) = fixity_type(4,idx); % side 4 (left)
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
        
        for idx = 1:num_dof
            if corner_fixity_type(1,idx) == 1
                fixity_map(1, 1, idx) = corner_fixity_type(1,idx); % Corner 1
            end
            if corner_fixity_type(2,idx) == 1
                fixity_map(end, 1, idx) = corner_fixity_type(2,idx); % Corner 2
            end
            if corner_fixity_type(3,idx) == 1
                fixity_map(end, end, idx) = corner_fixity_type(3,idx); % Corner 3
            end
            if corner_fixity_type(4,idx) == 1
                fixity_map(1, end, idx) = corner_fixity_type(4,idx); % Corner 4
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
    geom.normal_real_nodal = normal_real_nodal;   % [num_nodes x 3] for Plotting
    geom.normal_real       = normal_real;         % [num_elems x 4 x 3] for Solver
    
    bc.fixity     = fixity;
    bc.fixity_map = fixity_map;
    bc.presc      = func_BC_style2(fixity);     % convert boundary condition style
end