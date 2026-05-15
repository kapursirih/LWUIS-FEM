function plot_shell_load(geom, plotset)



%% setup figure
% Look for a figure with the tag 'myMainFigure'
myplot = findobj('type', 'figure', 'Tag', 'myplot');

if isempty(myplot)
    % If it doesn't exist, create it with the white background and the tag
    figure('Color', 'w', 'Tag', 'myplot', 'Name', 'surface plot');
else
    % If it does exist, just bring it to the front
    figure(myplot);
end

% setup the window of figure
window_size = [800, 600];
set(gcf, 'Color', 'w');
set(gcf, 'Position', [100, 100, window_size(1), window_size(2)]);




%% surface of geometry

% setup color and transparency
mesh_color = plotset.mesh_color;
mesh_alpha = plotset.mesh_alpha;
face_color = plotset.face_color;
face_alpha = plotset.face_alpha;
% arrow_scale = plotset.arrow_scale;

trisurf(geom.conn, ...
    geom.xyz(:,1), geom.xyz(:,2), geom.xyz(:,3), ...
    'FaceColor', face_color, ...
    'FaceAlpha', face_alpha, ...
    'EdgeColor', mesh_color, ...   % Controlled by input
    'EdgeAlpha', mesh_alpha ...   % Transparency for nicer look
    );

%% surface of pressure load

%{
hold on

norm_magn = geom.L / max(abs(vecnorm(geom.q_load(:,1:3),2,2)));
magn = plotset.magn * norm_magn;
geom.xyz_deform= geom.xyz + geom.q_load(:,1:3) * magn;
mesh_color = 'none';
mesh_alpha = 1;
face_color = [0.3 0.3 0.9];
face_alpha = 0.3;

% plot
trisurf(geom.conn, ...
    geom.xyz_deform(:,1), geom.xyz_deform(:,2), geom.xyz_deform(:,3), ...
    'FaceColor', face_color, ...
    'FaceAlpha', face_alpha, ...
    'EdgeColor', mesh_color, ...   % Controlled by input
    'EdgeAlpha', mesh_alpha ...   % Transparency for nicer look
    );


hold off
%}

%% plotting point load

% %{
hold on
scale = 1
norm_magn = scale / max(abs(vecnorm(geom.F_nodal(:,1:3),2,2)));
magn = plotset.magn * norm_magn;
geom.F_load = magn * geom.F_nodal(:,1:3);

% Add 'AutoScaleFactor' to each quiver3 command
geom.quiver = geom.xyz - geom.F_load;
quiver3(geom.quiver(:,1),geom.quiver(:,2),geom.quiver(:,3), ...
    geom.F_load(:,1),geom.F_load(:,2),geom.F_load(:,3), ...
    0, 'b', 'LineWidth', 1, 'MaxHeadSize', 0.3);


hold off
%}

%% --- 3. STYLING & AXIS TITLES ---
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
set(gca, 'Visible', 'off')
