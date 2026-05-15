function plot_shell_deform(geom, magn, show_boundary, mesh_color, face_color,~)
% PLOT_SHELL_DEFORM Flexible shell plotting function
% Inputs:
%   geom          : struct containing .xyz, .conn, .node_map, .U_nodal
%   magn          : scalar magnification factor
%   show_boundary : 1 = Show black outline, 0 = Hide outline
%   show_mesh     : 1 = Show mesh grid lines, 0 = Smooth surface only

    % --- SETTINGS ---

    % --- 1. PREPARE DATA ---
    geom.xyz_deform = geom.xyz + geom.U_nodal(:,1:3) * magn;

    % Configure alpha
        mesh_alpha = 0.7;
        face_alpha = 0.7;


    % --- 2. PLOT ---
    % figure('Color', 'w'); 
    window_size = [800, 600];
    set(gcf, 'Color', 'w');
    set(gcf, 'Position', [100, 100, window_size(1), window_size(2)]);
    
    % Surface Plot
    trisurf(geom.conn, ...
        geom.xyz_deform(:,1), geom.xyz_deform(:,2), geom.xyz_deform(:,3), ...
        'FaceColor', face_color, ...
        'FaceAlpha', face_alpha, ...
        'EdgeColor', mesh_color, ...   % Controlled by input
        'EdgeAlpha', mesh_alpha ...   % Transparency for nicer look
);
    hold on;

    % --- CONDITIONAL BOUNDARY PLOTTING ---
    if show_boundary == 1
        % Extract Edge Nodes
        edge_idx = [geom.node_map(:,1); ...
                    geom.node_map(end,:).'; ...
                    flip(geom.node_map(:,end)); ...
                    flip(geom.node_map(1,:)).'];
        geom.xyz_edge = geom.xyz(edge_idx, :);

        % Plot the boundary line
        plot3(geom.xyz_edge(:,1), geom.xyz_edge(:,2), geom.xyz_edge(:,3), ...
            '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 2);
    end

    hold off;

    % --- 3. STYLING & AXIS TITLES ---
    axis equal;
    axis tight
    grid off;      
    box off;       
    view(135, 25);
    
    xlabel('X', 'FontWeight', 'bold');
    ylabel('Y', 'FontWeight', 'bold');
    zlabel('Z', 'FontWeight', 'bold');
    
    set(gca, 'XTickLabel', [], 'YTickLabel', [], 'ZTickLabel', []);
    set(gca, 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k'); 
    set(gca, 'Color', 'none'); 

end