function nodal_loads = apply_nodal_line_load(xyz, xyz_start, xyz_end, load_dof, tol)
    % APPLY_NODAL_LINE_LOAD Distributes a line load to nodes along a specified vector.
    %
    % INPUTS:
    %   xyz       : Nx3 matrix [X, Y, Z] of all node coordinates in the mesh.
    %               (The row index is automatically treated as the Node ID).
    %   xyz_start : 1x3 vector [X, Y, Z] starting coordinate of the line load.
    %   xyz_end   : 1x3 vector [X, Y, Z] ending coordinate of the line load.
    %   load_dof  : 1xD vector of the distributed load per unit length.
    %               (e.g., [Fx, Fy, Fz, Mx, My, Mz] for D=6).
    %   tol       : (Optional) Tolerance for spatial floating-point comparisons.
    
    % 0. Initialization & Argument Checks
    if nargin < 5
        tol = 1e-4; % Default geometric tolerance
    end
    num_dof = size(load_dof, 2); 
    
    % 1. Define the line vector properties
    line_vec  = xyz_end - xyz_start;
    line_magn = norm(line_vec);
    line_dir  = line_vec / line_magn; % Unit direction vector of the line
    
    % 2. Detect nodes that lie geometrically on this line segment
    num_total_nodes = size(xyz, 1);
    nodes_on_line = zeros(num_total_nodes, 5); % Preallocate memory for speed
    count = 0; % Counter to track valid nodes
    
    for idx = 1:num_total_nodes
        xyz_idx = xyz(idx, :); % Current node [X, Y, Z]
        vec_idx = xyz_idx - xyz_start;
        
        % Geometric projections
        dist_along = dot(vec_idx, line_dir);         % Parallel distance from start
        dist_perp  = norm(cross(line_dir, vec_idx)); % Perpendicular distance to line
        
        % Check if the node is collinear AND falls between the start/end bounds
        if dist_perp <= tol && dist_along >= -tol && dist_along <= line_magn + tol
            count = count + 1;
            % Store: [NodeID, X, Y, Z, distance_from_start]
            nodes_on_line(count, :) = [idx, xyz_idx, dist_along];
        end
    end
    
    % Remove unused zero rows from the preallocated matrix (CRITICAL STEP)
    nodes_on_line = nodes_on_line(1:count, :);
    
    % Check if any valid nodes were actually found
    if isempty(nodes_on_line)
        warning('No nodes found on the specified line.');
        nodal_loads = [];
        return;
    end
    
    % 3. Sort nodes sequentially by their distance from the start point
    nodes_on_line = sortrows(nodes_on_line, 5);
    
    % 4. Initialize the output force matrix
    num_valid_nodes = size(nodes_on_line, 1);
    % Output format: [NodeID, DOF_1, DOF_2, ..., DOF_N]
    nodal_loads = zeros(num_valid_nodes, num_dof + 1); 
    nodal_loads(:, 1) = nodes_on_line(:, 1); % Assign Node IDs to the first column
    
    % 5. Distribute forces over each line segment (Autocalc fbne)
    for i = 1:(num_valid_nodes - 1)
        idx1 = i;
        idx2 = i + 1;
        
        % Calculate length of the current segment between adjacent nodes (Le)
        Le = nodes_on_line(idx2, 5) - nodes_on_line(idx1, 5);
        
        % Consistent load distribution for a linear edge element:
        % Half of the total segment load is assigned to each bounding node.
        F_segment = load_dof * (Le / 2); 
        
        % Accumulate segment forces into the specific nodes
        nodal_loads(idx1, 2:end) = nodal_loads(idx1, 2:end) + F_segment;
        nodal_loads(idx2, 2:end) = nodal_loads(idx2, 2:end) + F_segment;
    end
end