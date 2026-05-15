function plot_shell_load(geom, plotset)

% --- 2. PLOT ---
% figure('Color', 'w');
window_size = [800, 600];
set(gcf, 'Color', 'w');
set(gcf, 'Position', [100, 100, window_size(1), window_size(2)]);

mesh_color = plotset.mesh_color;
mesh_alpha = plotset.mesh_alpha;
face_color = plotset.face_color;
face_alpha = plotset.face_alpha;


% Surface Plot
trisurf(geom.conn, ...
    geom.xyz(:,1), geom.xyz(:,2), geom.xyz(:,3), ...
    'FaceColor', face_color, ...
    'FaceAlpha', face_alpha, ...
    'EdgeColor', mesh_color, ...   % Controlled by input
    'EdgeAlpha', mesh_alpha ...   % Transparency for nicer look
    );

hold on

norm_magn = geom.L / max(abs(vecnorm(geom.q_load(:,1:3),2,2)));
magn = plotset.magn * norm_magn;


geom.xyz_deform= geom.xyz + geom.q_load(:,1:3) * magn;
mesh_color = 'none';
mesh_alpha = 1;
face_color = [0.3 0.3 0.9];
face_alpha = 0.3;

% Surface Plot
trisurf(geom.conn, ...
    geom.xyz_deform(:,1), geom.xyz_deform(:,2), geom.xyz_deform(:,3), ...
    'FaceColor', face_color, ...
    'FaceAlpha', face_alpha, ...
    'EdgeColor', mesh_color, ...   % Controlled by input
    'EdgeAlpha', mesh_alpha ...   % Transparency for nicer look
    );


hold off

% --- 3. STYLING & AXIS TITLES ---
axis equal;
grid off;
box off;
view(135, 25);

xlabel('X', 'FontWeight', 'bold');
ylabel('Y', 'FontWeight', 'bold');
zlabel('Z', 'FontWeight', 'bold');

set(gca, 'XTickLabel', [], 'YTickLabel', [], 'ZTickLabel', []);
set(gca, 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k');
set(gca, 'Color', 'none');
