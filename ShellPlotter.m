classdef ShellPlotter < handle
    % SHELLPLOTTER Object-Oriented visualization tool for FEM shell elements.
    % This class generates publication-quality 3D plots, handles contour
    % mapping, and animates structural deformation.
    %
    % USAGE:
    %   plotter = ShellPlotter(geom);
    %   plotter.magnification = 50;
    %   plotter.plotShell(W_disp);
    %   plotter.plotEdges();
    %
    % PROPERTIES (Configurable):
    %   magnification : Scalar to exaggerate deformation (Default: 0)
    %   show_boundary : Boolean to toggle thick black edges (Default: true)
    %   view_angle    : [Azimuth, Elevation] for 3D camera (Default: [135, 25])
    %   face_alpha    : Transparency of the shell from 0 to 1 (Default: 0.7)
    %   mesh_alpha    : Transparency of the element grid lines (Default: 0.7)
    %
    % CORE METHODS:
    %   plotShell(res) : Plots the 3D faces (colors by 'res' if provided)
    %   plotEdges()    : Traces the outer boundary with a thick line
    %   export(name)   : Saves 600 DPI .png and vector .emf files
    %
    % DIAGNOSTIC METHODS:
    %   plotLoads(scl) : Draws red arrows at force locations (scaled by 'scl')
    %   plotSupports(n): Draws blue triangles at supported Node IDs 'n'
    %   plotMinMax(r)  : Auto-locates and labels highest/lowest values in 'r'
    %   plotGhost()    : Draws a dashed wireframe of the undeformed mesh
    %   plotShrink(sf) : Shrinks elements by factor 'sf' to expose duplicates
    %
    % ANIMATION METHODS:
    %   animate(name, max_magn, res) : GIFs the structure bending
    %   animateRotation(name, deg)   : GIFs the camera orbiting the structure

    properties
        % Core Data
        geom

        % Plot Settings
        magnification = 0;
        show_boundary = true;

        face_color = [0.8 0.8 0.8];
        face_alpha = 0.7;

        edge_color = [0.3 0.3 0.3];
        edge_alpha = 0.7;

        view_angle = [135, 25];

        h_node_labels = []; % Stores node text
        h_elem_labels = []; % Stores element text
        h_load_labels = []; % <--- ADD THIS LINE! Stores load text

        % Boundary Edge Settings
        boundary_color = [0.1 0.1 0.1]; % Default: Dark gray/black
        boundary_width = 1.5;           % Default: Thick line
        boundary_style = '-';           % Default: Solid line

        % *** ANIMATION UPDATE 1/3: Graphics Handles ***
        fig_handle % Stores the figure window handle
        h_shell    % Stores the actual patch object handle (for updating)
        h_boundary % Stores the boundary line object handle (for updating)
    end

    methods
        % --- 1. CONSTRUCTOR ---
        function obj = ShellPlotter(input_geom)
            obj.geom = input_geom;
        end

        % --- 2. HELPER METHOD: Setup Figure ---
        % Creates the window and applies styling so we don't repeat code!
        function setupFigure(obj)
            if isempty(obj.fig_handle) || ~isvalid(obj.fig_handle)
                window_size = [800, 600];
                obj.fig_handle = figure('Color', 'w', 'Position', [100, 100, window_size(1), window_size(2)]);
                hold on; axis equal; axis tight; grid off; box off;
                view(obj.view_angle(1), obj.view_angle(2));
                set(gca, 'XTickLabel', [], 'YTickLabel', [], 'ZTickLabel', [], 'Color', 'none', 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k');
            else
                figure(obj.fig_handle); % Bring to front if it already exists
                hold on;
            end
        end

        % --- 3. PLOT SHELL FACES ---
        function plotShell(obj, result_vector)
            obj.setupFigure(); % Automatically build/prep the window
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;

            if nargin > 1 && ~isempty(result_vector)
                obj.h_shell = patch('Faces', obj.geom.conn, 'Vertices', xyz_deform, ...
                    'FaceVertexCData', result_vector, 'FaceColor', 'interp', ...
                    'FaceAlpha', obj.face_alpha, 'EdgeColor', obj.edge_color, ...
                    'EdgeAlpha', obj.edge_alpha);
                colormap('turbo'); colorbar;
            else
                obj.h_shell = patch('Faces', obj.geom.conn, 'Vertices', xyz_deform, ...
                    'FaceColor', obj.face_color, 'FaceAlpha', obj.face_alpha, ...
                    'EdgeColor', obj.edge_color, 'EdgeAlpha', obj.edge_alpha);
            end
        end

        % --- 4. PLOT BOUNDARY EDGES ---
        function plotEdges(obj)
            obj.setupFigure(); % Ensures the window exists!
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;

            % Extract the boundary nodes in order around the perimeter
            edge_idx = [obj.geom.node_map(:,1); obj.geom.node_map(end,:).'; ...
                flip(obj.geom.node_map(:,end)); flip(obj.geom.node_map(1,:)).'];
            xyz_edge = xyz_deform(edge_idx, :);

            % Plot using your dynamic properties!
            obj.h_boundary = plot3(xyz_edge(:,1), xyz_edge(:,2), xyz_edge(:,3), ...
                obj.boundary_style, ...
                'Color', obj.boundary_color, ...
                'LineWidth', obj.boundary_width);
        end

        % --- 5. UPDATE GEOMETRY (For Animation) ---
        function updateGeometry(obj)
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;

            % Update shell if it was plotted
            if ~isempty(obj.h_shell) && isvalid(obj.h_shell)
                set(obj.h_shell, 'Vertices', xyz_deform);
            end

            % Update boundary if it was plotted
            if ~isempty(obj.h_boundary) && isvalid(obj.h_boundary)
                edge_idx = [obj.geom.node_map(:,1); obj.geom.node_map(end,:).'; ...
                    flip(obj.geom.node_map(:,end)); flip(obj.geom.node_map(1,:)).'];
                xyz_edge = xyz_deform(edge_idx, :);
                set(obj.h_boundary, 'XData', xyz_edge(:,1), 'YData', xyz_edge(:,2), 'ZData', xyz_edge(:,3));
            end
            drawnow limitrate;
        end

        % --- 6. ANIMATE ---
        function animate(obj, filename, max_magn, result_vector)
            original_magn = obj.magnification;
            obj.magnification = 0;

            % Clear figure to start fresh
            if ~isempty(obj.fig_handle) && isvalid(obj.fig_handle)
                clf(obj.fig_handle);
            end

            % Draw base frame based on user preferences
            if nargin > 3 && ~isempty(result_vector)
                obj.plotShell(result_vector);
            else
                obj.plotShell();
            end
            if obj.show_boundary
                obj.plotEdges();
            end

            fprintf('Generating animation: %s.gif... ', filename);
            gif_filename = [filename '.gif'];

            for i = 1:20
                obj.magnification = max_magn * (i / 20);
                obj.updateGeometry();

                frame = getframe(obj.fig_handle);
                im = frame2im(frame);
                [imind, cm] = rgb2ind(im, 256);

                if i == 1
                    imwrite(imind, cm, gif_filename, 'gif', 'Loopcount', inf, 'DelayTime', 0.05);
                else
                    imwrite(imind, cm, gif_filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.05);
                end
            end
            obj.magnification = original_magn;
            fprintf('Done!\n');
        end

        % --- 7. EXPORT ---
        function export(obj, filename)
            if isempty(obj.fig_handle) || ~isvalid(obj.fig_handle)
                warning('No active figure to export.'); return;
            end
            figure(obj.fig_handle);
            exportgraphics(obj.fig_handle, [filename '.png'], 'ContentType', 'image', 'Resolution', 600);
            exportgraphics(obj.fig_handle, [filename '.emf'], 'ContentType', 'vector');
            fprintf('Saved %s.png and %s.emf\n', filename, filename);
        end

        % --- 10. PLOT LOAD ARROWS ---
        function plotLoads(obj, load_scale)
            % Draws red arrows at nodes where forces are applied.
            % Inputs:
            %   load_scale : (Optional) Multiplier to make arrows bigger/smaller
            if nargin < 2
                load_scale = 1.0;
            end

            obj.setupFigure();
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;

            % Extract force components
            Fx = obj.geom.F_nodal(:,1);
            Fy = obj.geom.F_nodal(:,2);
            Fz = obj.geom.F_nodal(:,3);

            % Find nodes with actual loads applied (logical array)
            active_nodes = (Fx ~= 0) | (Fy ~= 0) | (Fz ~= 0);

            % Draw the arrows if any exist
            if any(active_nodes)
                quiver3(xyz_deform(active_nodes, 1), xyz_deform(active_nodes, 2), xyz_deform(active_nodes, 3), ...
                    Fx(active_nodes), Fy(active_nodes), Fz(active_nodes), ...
                    load_scale, 'Color', 'r', 'LineWidth', 2, 'MaxHeadSize', 0.5);
            else
                fprintf('Notice: No active loads found in geom.F_nodal to plot.\n');
            end
        end

        % --- 10b. PLOT LOAD LABELS (Smart Toggle) ---
        function plotLoads_label(obj, state, font_size, text_color, unit_string)
            % Displays the numeric magnitude of active forces at loaded nodes.
            % Inputs:
            %   state       : 'on' or 'off' (Default: 'on')
            %   font_size   : (Optional) Default 10
            %   text_color  : (Optional) Default Dark Red [0.7 0 0]
            %   unit_string : (Optional) e.g., 'kN' or 'N' (Default: '')
            
            if nargin < 5; unit_string = ''; end
            if nargin < 4; text_color = [0.7 0 0]; end % Dark Red
            if nargin < 3; font_size = 10; end
            if nargin < 2; state = 'on'; end
            
            % 1. Clean up old labels so they don't overlap!
            if ~isempty(obj.h_load_labels) && all(isvalid(obj.h_load_labels))
                delete(obj.h_load_labels);
            end
            if strcmpi(state, 'off')
                return;
            end
            
            obj.setupFigure();
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;
            
            % 2. Extract force components
            Fx = obj.geom.F_nodal(:,1);
            Fy = obj.geom.F_nodal(:,2);
            Fz = obj.geom.F_nodal(:,3);
            
            % Find exact Node IDs that have loads
            active_nodes = find((Fx ~= 0) | (Fy ~= 0) | (Fz ~= 0));
            
            if isempty(active_nodes)
                fprintf('Notice: No active loads found to label.\n');
                return;
            end
            
            % 3. Build the smart text strings
            num_loads = length(active_nodes);
            labels = cell(num_loads, 1);
            origins = zeros(num_loads, 3);
            
            for i = 1:num_loads
                idx = active_nodes(i);
                origins(i, :) = xyz_deform(idx, :);
                
                % Build a dynamic string ignoring zero-forces
                strs = {};
                if Fx(idx) ~= 0; strs{end+1} = sprintf('Fx: %g', Fx(idx)); end
                if Fy(idx) ~= 0; strs{end+1} = sprintf('Fy: %g', Fy(idx)); end
                if Fz(idx) ~= 0; strs{end+1} = sprintf('Fz: %g', Fz(idx)); end
                
                % Combine them (e.g., "Fx: 10, Fz: -50 kN")
                % Two spaces at the front push the text away from the arrow/node
                labels{i} = ['  ', strjoin(strs, ', '), ' ', unit_string]; 
            end
            
            % 4. Draw the text labels
            obj.h_load_labels = text(origins(:,1), origins(:,2), origins(:,3), labels, ...
                'Color', text_color, 'FontSize', font_size, 'FontWeight', 'bold', ...
                'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
        end

        % --- 11. PLOT GHOST (UNDEFORMED) MESH ---
        function plotGhost(obj)
            % Draws the original, undeformed geometry as a faint wireframe
            obj.setupFigure();

            patch('Faces', obj.geom.conn, ...
                'Vertices', obj.geom.xyz, ... % Uses ORIGINAL coordinates!
                'FaceColor', 'none', ...
                'EdgeColor', [0.7 0.7 0.7], ... % Light gray
                'EdgeAlpha', 0.5, ... % Light gray
                'LineStyle', ':', ...           % Dashed lines
                'LineWidth', 1.0);
        end

        % --- 12. PLOT SUPPORTS (Text Labels) ---
        function plotSupports_label(obj, fixity_data)
            % Draws a small marker and a text label showing locked DOFs.
            % Inputs:
            %   fixity_data : [NodeID, UX, UY, UZ, RX, RY, RZ] (1=Fixed, 0=Free)

            if nargin < 2 || isempty(fixity_data) || size(fixity_data, 2) < 7
                warning('Notice: fixity_data must have 7 columns: [NodeID, UX, UY, UZ, RX, RY, RZ].');
                return;
            end

            obj.setupFigure();
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;

            % The names we will print for each of the 6 DOFs
            dof_names = {'Ux', 'Uy', 'Uz', 'Rx', 'Ry', 'Rz'};

            for i = 1:size(fixity_data, 1)
                node_id = fixity_data(i, 1);
                dofs = fixity_data(i, 2:7);

                % If all DOFs are 0, SKIP this node!
                if ~any(dofs)
                    continue;
                end

                % Get coordinates
                Cx = xyz_deform(node_id, 1);
                Cy = xyz_deform(node_id, 2);
                Cz = xyz_deform(node_id, 3);

                % 1. Draw a simple red dot at the node so you know exactly where it is
                plot3(Cx, Cy, Cz, '.', 'MarkerSize', 15, 'Color', 'r');

                % 2. Build the text string (e.g., if [1 1 0 0 0 0], it makes 'Ux, Uy')
                % This extracts only the names where the dofs array is exactly 1
                active_dofs = dof_names(dofs == 1);
                label_str = strjoin(active_dofs, ', ');

                % 3. Print the text directly onto the 3D plot!
                % We add two spaces '  ' to the front so it doesn't overlap the red dot
                text(Cx, Cy, Cz, ['  ', label_str], ...
                    'Color', 'k', ...             % Black text
                    'FontWeight', 'bold', ...     % Make it bold
                    'FontSize', 10, ...           % Font size
                    'VerticalAlignment', 'middle');
            end
        end

        % --- 22. PLOT NODE LABELS (Multi-Tool) ---
        function plotNodeLabels(obj, state, display_type, font_size, text_color)
            % Displays Node Labels, Internal IDs, or both!
            % Inputs:
            %   state        : 'on' or 'off' (Default: 'on')
            %   display_type : 'label', 'id', or 'both' (Default: 'label')
            %   font_size    : (Optional) Default 10
            %   text_color   : (Optional) Default 'b' (Blue)

            if nargin < 5; text_color = 'b'; end
            if nargin < 4; font_size = 10; end
            if nargin < 3 || isempty(display_type); display_type = 'label'; end
            if nargin < 2; state = 'on'; end

            % 1. Clean up old labels
            if ~isempty(obj.h_node_labels) && all(isvalid(obj.h_node_labels))
                delete(obj.h_node_labels);
            end
            if strcmpi(state, 'off')
                return;
            end

            obj.setupFigure();
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;
            num_nodes = size(xyz_deform, 1);

            % Generate the internal 1-to-N IDs
            internal_ids = cellstr(string((1:num_nodes)'));
            % Check if the physical labels exist
            has_labels = isfield(obj.geom, 'node_label') && ~isempty(obj.geom.node_label);
            if has_labels
                physical_labels = cellstr(num2str(obj.geom.node_label(:)));
            else
                physical_labels = internal_ids; % Fallback
            end

            % 2. Decide what text to build based on user choice!
            switch lower(display_type)
                case 'label'
                    if has_labels
                        labels = physical_labels;
                        disp_color = text_color; disp_weight = 'bold';
                    else
                        fprintf('Notice: node_label missing. Showing internal node_id.\n');
                        labels = strcat('[', internal_ids, ']');
                        disp_color = [0.5 0.5 0.5]; disp_weight = 'normal';
                    end

                case 'id'
                    % Strictly show the internal matrix row index
                    labels = strcat('[', internal_ids, ']');
                    disp_color = [0.5 0.1 0.5]; % Purple for internal indices
                    disp_weight = 'normal';

                case 'both'
                    if has_labels
                        % Combine them! Example: "500 [Idx: 25]"
                        labels = strcat(physical_labels, '[', internal_ids, ']');
                        disp_color = text_color; disp_weight = 'bold';
                    else
                        % If there are no labels, just show the ID
                        labels = strcat('[', internal_ids, ']');
                        disp_color = [0.5 0.1 0.5]; disp_weight = 'normal';
                    end

                otherwise
                    error('display_type must be ''label'', ''id'', or ''both''.');
            end

            % 3. Draw the text
            obj.h_node_labels = text(xyz_deform(:,1), xyz_deform(:,2), xyz_deform(:,3), labels, ...
                'Color', disp_color, 'FontSize', font_size, 'FontWeight', disp_weight, ...
                'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
        end

        % --- 23. PLOT ELEMENT LABELS (Multi-Tool) ---
        function plotElementLabels(obj, state, display_type, font_size, text_color)
            % Displays Element Labels, Internal IDs, or both!
            % Inputs:
            %   state        : 'on' or 'off' (Default: 'on')
            %   display_type : 'label', 'id', or 'both' (Default: 'label')
            %   font_size    : (Optional) Default 10
            %   text_color   : (Optional) Default Dark Red [0.6 0 0]
            
            if nargin < 5; text_color = [0.6 0 0]; end
            if nargin < 4; font_size = 10; end
            if nargin < 3 || isempty(display_type); display_type = 'label'; end
            if nargin < 2; state = 'on'; end
            
            % 1. Clean up old labels
            if ~isempty(obj.h_elem_labels) && all(isvalid(obj.h_elem_labels))
                delete(obj.h_elem_labels);
            end
            if strcmpi(state, 'off')
                return;
            end
            
            obj.setupFigure();
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;
            conn = obj.geom.conn;
            num_elems = size(conn, 1);
            
            % Calculate the center of every element simultaneously
            P1 = xyz_deform(conn(:,1), :);
            P2 = xyz_deform(conn(:,2), :);
            P3 = xyz_deform(conn(:,3), :);
            P4 = xyz_deform(conn(:,4), :);
            centers = (P1 + P2 + P3 + P4) / 4;
            
            % Generate the internal 1-to-N IDs (using modern string to avoid padding)
            internal_ids = cellstr(string((1:num_elems)'));
            
            % Check if the physical labels exist
            has_labels = isfield(obj.geom, 'elem_label') && ~isempty(obj.geom.elem_label);
            if has_labels
                physical_labels = cellstr(num2str(obj.geom.elem_label(:)));
            else
                physical_labels = internal_ids; % Fallback
            end
            
            % 2. Decide what text to build based on user choice!
            switch lower(display_type)
                case 'label'
                    if has_labels
                        labels = physical_labels;
                        disp_color = text_color; disp_weight = 'bold';
                    else
                        fprintf('Notice: elem_label missing. Showing internal elem_id.\n');
                        labels = strcat('[', internal_ids, ']');
                        disp_color = [0.5 0.5 0.5]; disp_weight = 'normal';
                    end
                    
                case 'id'
                    % Strictly show the internal matrix row index
                    labels = strcat('[', internal_ids, ']');
                    disp_color = [0.5 0.1 0.5]; % Purple for internal indices
                    disp_weight = 'normal';
                    
                case 'both'
                    if has_labels
                        % Combine them! Example: "105 [25]"
                        labels = strcat(physical_labels, '[', internal_ids, ']');
                        disp_color = text_color; disp_weight = 'bold';
                    else
                        % If there are no labels, just show the ID
                        labels = strcat('[', internal_ids, ']');
                        disp_color = [0.5 0.1 0.5]; disp_weight = 'normal';
                    end
                    
                otherwise
                    error('display_type must be ''label'', ''id'', or ''both''.');
            end
            
            % 3. Draw the text at the element centroids!
            obj.h_elem_labels = text(centers(:,1), centers(:,2), centers(:,3), labels, ...
                'Color', disp_color, 'FontSize', font_size, 'FontWeight', disp_weight, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
        end

        % --- 12. PLOT SUPPORTS (Camera-Facing 6-DOF Hexagons) ---
        function plotSupports(obj, fixity_data, hex_scale)
            % Draws a segmented hexagon that always faces the camera (Billboarding).
            % Only draws on nodes that have at least one locked DOF.

            if nargin < 3
                hex_scale = 1.0;
            end
            if nargin < 2 || isempty(fixity_data) || size(fixity_data, 2) < 7
                warning('Notice: fixity_data must have 7 columns: [NodeID, UX, UY, UZ, RX, RY, RZ].');
                return;
            end

            obj.setupFigure();
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;

            % Automatically scale the hexagon based on the overall model size
            model_size = max(max(xyz_deform) - min(xyz_deform));
            R = model_size * 0.02 * hex_scale;

            % --- BILLBOARDING MATH ---
            c_pos = campos(gca);
            c_targ = camtarget(gca);
            cam_dir = c_pos - c_targ;
            cam_dir = cam_dir / norm(cam_dir);

            Up_vec = [0, 0, 1];
            if abs(dot(cam_dir, Up_vec)) > 0.99
                Up_vec = [0, 1, 0];
            end
            U = cross(Up_vec, cam_dir); U = U / norm(U);
            V = cross(cam_dir, U);      V = V / norm(V);

            theta = (0:6) * (pi/3) + (pi/6);
            faces = []; verts = []; colors = []; vert_idx = 1;

            dof_colors = [
                0.0, 0.4, 0.8; 0.2, 0.6, 1.0; 0.4, 0.8, 1.0;
                0.8, 0.4, 0.0; 1.0, 0.6, 0.2; 1.0, 0.8, 0.4
                ];

            % Loop through the fixity data
            for i = 1:size(fixity_data, 1)
                node_id = fixity_data(i, 1);
                dofs = fixity_data(i, 2:7);

                % ---> THE FIX: If all DOFs are 0, SKIP this node! <---
                if ~any(dofs)
                    continue;
                end

                Cx = xyz_deform(node_id, 1);
                Cy = xyz_deform(node_id, 2);
                Cz = xyz_deform(node_id, 3);

                hex_x = Cx + R * (cos(theta)*U(1) + sin(theta)*V(1));
                hex_y = Cy + R * (cos(theta)*U(2) + sin(theta)*V(2));
                hex_z = Cz + R * (cos(theta)*U(3) + sin(theta)*V(3));

                for j = 1:6
                    if dofs(j) == 1
                        v_slice = [
                            Cx, Cy, Cz;
                            hex_x(j), hex_y(j), hex_z(j);
                            hex_x(j+1), hex_y(j+1), hex_z(j+1)
                            ];

                        verts = [verts; v_slice];
                        faces = [faces; vert_idx, vert_idx+1, vert_idx+2];
                        colors = [colors; dof_colors(j, :)];
                        vert_idx = vert_idx + 3;
                    end
                end

                % Draw full wireframe outline ONLY for supported nodes
                plot3(hex_x, hex_y, hex_z, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5);
            end

            if ~isempty(faces)
                patch('Faces', faces, 'Vertices', verts, ...
                    'FaceVertexCData', colors, 'FaceColor', 'flat', ...
                    'EdgeColor', 'k', 'LineWidth', 0.75);
            end
        end

        % --- 13. SET COLOR LIMITS ---
        function setColorLimits(obj, min_val, max_val)
            % Locks the colorbar scale so multiple plots can be compared accurately.
            obj.setupFigure();

            % Note: 'clim' is the modern MATLAB command. If you are on a very
            % old version of MATLAB (pre-R2022a), change this to 'caxis'.
            clim([min_val, max_val]);

        end

        % --- 14. PLOT MIN/MAX HOTSPOTS ---
        function plotMinMax(obj, result_vector, unit_string)
            % Finds the absolute maximum and minimum values in the result vector
            % and adds highly visible target markers and text labels to the 3D plot.
            % Inputs:
            %   result_vector : The Nx1 data array (e.g., Stresses or Displacements)
            %   unit_string   : (Optional) String to append to the label (e.g., 'MPa' or 'mm')

            if nargin < 3
                unit_string = '';
            end

            obj.setupFigure();
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;

            % Find the values and their Node IDs (Index)
            [max_val, max_idx] = max(result_vector);
            [min_val, min_idx] = min(result_vector);

            % --- PLOT MAXIMUM (Red Marker) ---
            plot3(xyz_deform(max_idx,1), xyz_deform(max_idx,2), xyz_deform(max_idx,3), ...
                'ro', 'MarkerSize', 12, 'LineWidth', 2); % Draw a red circle

            text(xyz_deform(max_idx,1), xyz_deform(max_idx,2), xyz_deform(max_idx,3), ...
                sprintf('  MAX: %.2e %s', max_val, unit_string), ...
                'Color', 'r', 'FontWeight', 'bold', 'FontSize', 11);

            % --- PLOT MINIMUM (Blue Marker) ---
            plot3(xyz_deform(min_idx,1), xyz_deform(min_idx,2), xyz_deform(min_idx,3), ...
                'bo', 'MarkerSize', 12, 'LineWidth', 2); % Draw a blue circle

            text(xyz_deform(min_idx,1), xyz_deform(min_idx,2), xyz_deform(min_idx,3), ...
                sprintf('  MIN: %.2e %s', min_val, unit_string), ...
                'Color', 'b', 'FontWeight', 'bold', 'FontSize', 11);
        end

        % --- 15. PLOT SHRUNKEN ELEMENTS (EXPLODED VIEW) ---
        function plotShrink(obj, shrink_factor)
            % Shrinks each element towards its own centroid to reveal mesh gaps.
            % Inputs:
            %   shrink_factor : Decimal from 0 to 1 (e.g., 0.15 = 15% shrink)

            if nargin < 2
                shrink_factor = 0.15; % Default shrink is 15%
            end

            obj.setupFigure();
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;

            num_elems = size(obj.geom.conn, 1);
            nodes_per_elem = size(obj.geom.conn, 2);

            % Preallocate disconnected faces and vertices
            % Each element gets its own unique nodes now!
            shrink_verts = zeros(num_elems * nodes_per_elem, 3);
            shrink_faces = zeros(num_elems, nodes_per_elem);

            vert_idx = 1;

            for i = 1:num_elems
                % Get the original nodes for this single element
                elem_nodes = obj.geom.conn(i, :);
                elem_coords = xyz_deform(elem_nodes, :);

                % Calculate the centroid of this element
                centroid = mean(elem_coords, 1);

                % Pull the corners toward the centroid
                % Math: New_Pos = Centroid + (1 - shrink) * (Old_Pos - Centroid)
                shrunken_coords = centroid + (1 - shrink_factor) * (elem_coords - centroid);

                % Store them in the new disconnected arrays
                range = vert_idx : (vert_idx + nodes_per_elem - 1);
                shrink_verts(range, :) = shrunken_coords;
                shrink_faces(i, :) = range; % New connectivity!

                vert_idx = vert_idx + nodes_per_elem;
            end

            % Plot the unwelded, shrunken mesh!
            patch('Faces', shrink_faces, ...
                'Vertices', shrink_verts, ...
                'FaceColor', [0.85 0.85 0.95], ... % Light blue-gray
                'EdgeColor', 'k', ...
                'LineWidth', 0.5);

            title(sprintf('Element Shrink Plot (%.0f%%)', shrink_factor * 100));
        end

        % --- THE ULTIMATE SYMMETRY FUNCTION ---
        function plotSymmetry(obj, mirror_axes, offsets, result_vector)
            % Expands a 1/2, 1/4, or 1/8 model into a full model across offset planes.
            % Inputs:
            %   mirror_axes   : 'x', 'y', 'z', or a cell array like {'x', 'y'}
            %   offsets       : Array of offset values matching the axes (Default: 0)
            %   result_vector : (Optional) Data for contour coloring

            % Handle optional inputs cleanly
            if nargin < 4; result_vector = []; end
            if nargin < 3 || isempty(offsets); offsets = zeros(size(mirror_axes)); end
            if ischar(mirror_axes); mirror_axes = {mirror_axes}; end

            obj.setupFigure();

            % 1. Start with the original simulated piece
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;
            pieces_xyz = {xyz_deform};
            pieces_conn = {obj.geom.conn};

            % 2. The Duplication Engine
            % This loop automatically generates 2 pieces for a half model,
            % 4 pieces for a quarter model, and 8 pieces for a 1/8 model!
            for i = 1:length(mirror_axes)
                ax = lower(mirror_axes{i});
                c = offsets(i);

                num_current_pieces = length(pieces_xyz);
                for j = 1:num_current_pieces
                    % Copy the coordinates of an existing piece
                    xyz_new = pieces_xyz{j};

                    % Apply the reflection and offset math
                    if ax == 'x', xyz_new(:,1) = 2*c - xyz_new(:,1); end
                    if ax == 'y', xyz_new(:,2) = 2*c - xyz_new(:,2); end
                    if ax == 'z', xyz_new(:,3) = 2*c - xyz_new(:,3); end

                    % Automatically flip the connectivity!
                    % (If it was already flipped, flipping it again fixes it for double-reflections)
                    conn_new = fliplr(pieces_conn{j});

                    % Store the newly generated piece
                    pieces_xyz{end+1} = xyz_new;
                    pieces_conn{end+1} = conn_new;
                end
            end

            % 3. Draw all the newly generated pieces
            % (We skip index 1 because plotShell usually draws the original)
            for i = 2:length(pieces_xyz)
                if ~isempty(result_vector)
                    patch('Faces', pieces_conn{i}, 'Vertices', pieces_xyz{i}, ...
                        'FaceVertexCData', result_vector, 'FaceColor', 'interp', ...
                        'FaceAlpha', obj.face_alpha, 'EdgeColor', obj.edge_color, ...
                        'EdgeAlpha', obj.edge_alpha);
                else
                    patch('Faces', pieces_conn{i}, 'Vertices', pieces_xyz{i}, ...
                        'FaceColor', obj.face_color, 'FaceAlpha', obj.face_alpha, ...
                        'EdgeColor', obj.edge_color, 'EdgeAlpha', obj.edge_alpha);
                end
            end
        end

        % --- 24. PLOT GLOBAL TRIAD ---
        function plotTriad(obj, triad_scale, origin)
            % Draws a Global X-Y-Z coordinate axis triad.
            % Inputs:
            %   triad_scale : (Optional) Multiplier for arrow size (Default: 1.0)
            %   origin      : (Optional) [X, Y, Z] location (Default: [0, 0, 0])
            
            if nargin < 3 || isempty(origin); origin = [0, 0, 0]; end
            if nargin < 2; triad_scale = 1.0; end
            
            obj.setupFigure();
            xyz = obj.geom.xyz;
            
            % Auto-scale the triad to be 15% of the overall model size
            model_size = max(max(xyz) - min(xyz));
            L = model_size * 0.15 * triad_scale; 
            
            % Draw Arrows (Red=X, Green=Y, Blue=Z)
            % AutoScale is 'off' so they draw exactly at length L
            quiver3(origin(1), origin(2), origin(3), L, 0, 0, 'Color', 'r', 'LineWidth', 3, 'MaxHeadSize', 0.5, 'AutoScale', 'off');
            quiver3(origin(1), origin(2), origin(3), 0, L, 0, 'Color', 'g', 'LineWidth', 3, 'MaxHeadSize', 0.5, 'AutoScale', 'off');
            quiver3(origin(1), origin(2), origin(3), 0, 0, L, 'Color', 'b', 'LineWidth', 3, 'MaxHeadSize', 0.5, 'AutoScale', 'off');
            
            % Add Text Labels
            text(origin(1)+L*1.1, origin(2), origin(3), 'X', 'Color', 'r', 'FontWeight', 'bold', 'FontSize', 12);
            text(origin(1), origin(2)+L*1.1, origin(3), 'Y', 'Color', 'g', 'FontWeight', 'bold', 'FontSize', 12);
            text(origin(1), origin(2), origin(3)+L*1.1, 'Z', 'Color', 'b', 'FontWeight', 'bold', 'FontSize', 12);
        end

        % --- 25. PLOT LOCAL ELEMENT AXES ---
        function plotLocalAxes(obj, arrow_scale)
            % Draws the local coordinate system (x', y', z') for every shell element.
            % Red = Local X, Green = Local Y, Blue = Local Z (Normal)
            
            if nargin < 2; arrow_scale = 1.0; end
            obj.setupFigure();
            
            xyz_deform = obj.geom.xyz + obj.geom.U_nodal(:,1:3) * obj.magnification;
            conn = obj.geom.conn;
            
            % 1. Get Element Centroids and Corner Nodes
            P1 = xyz_deform(conn(:,1), :);
            P2 = xyz_deform(conn(:,2), :);
            P3 = xyz_deform(conn(:,3), :);
            P4 = xyz_deform(conn(:,4), :);
            centers = (P1 + P2 + P3 + P4) / 4;
            
            % 2. Calculate Local X (V1) - Standard convention is Node 1 to Node 2
            V1 = P2 - P1;
            L1 = sqrt(sum(V1.^2, 2));
            V1 = V1 ./ L1; % Normalize to length 1
            
            % 3. Calculate Local Z (V3) - Use your existing element normals!
            if isfield(obj.geom, 'normal_ele') && ~isempty(obj.geom.normal_ele)
                % Extract the first node's normal for the flat element
                V3 = obj.geom.normal_ele(:, 1, :); 
                V3 = reshape(V3, [], 3); % Safely format to [Num_elem x 3]
            else
                % Fallback: Cross product of diagonals if normals are missing
                V3 = cross(P3 - P1, P4 - P2, 2);
                L3 = sqrt(sum(V3.^2, 2));
                V3 = V3 ./ L3;
            end
            
            % 4. Calculate Local Y (V2) - Orthogonal to V3 and V1
            V2 = cross(V3, V1, 2);
            L2 = sqrt(sum(V2.^2, 2));
            V2 = V2 ./ L2; % Normalize just to be safe
            
            % 5. Scaling
            model_size = max(max(xyz_deform) - min(xyz_deform));
            L = model_size * 0.05 * arrow_scale; % Auto-scale to 5% of model size
            
            % 6. Plot the Triads (Vectorized quiver3!)
            quiver3(centers(:,1), centers(:,2), centers(:,3), V1(:,1), V1(:,2), V1(:,3), ...
                L, 'Color', 'r', 'LineWidth', 1.2, 'MaxHeadSize', 0.5, 'AutoScale', 'off'); % Local X
                
            quiver3(centers(:,1), centers(:,2), centers(:,3), V2(:,1), V2(:,2), V2(:,3), ...
                L, 'Color', 'g', 'LineWidth', 1.2, 'MaxHeadSize', 0.5, 'AutoScale', 'off'); % Local Y
                
            quiver3(centers(:,1), centers(:,2), centers(:,3), V3(:,1), V3(:,2), V3(:,3), ...
                L, 'Color', 'b', 'LineWidth', 1.2, 'MaxHeadSize', 0.5, 'AutoScale', 'off'); % Local Z
        end
    end
end