figure('Color', 'w'); 


magn = 0*FEM.L;
export_file = 0;
mirror = geom;
mirror.xyz = geom.xyz .* [1 -1 1]
show_boundary = 0;
mesh_color = [0.6 0.6 0.6];
face_color = [0.95 0.95 0.95]
plot_shell_deform(mirror, magn, show_boundary, mesh_color,face_color,export_file)

hold on
mirror = geom;
mirror.xyz = geom.xyz .* [-1 1 1]
show_boundary = 0;
mesh_color = [0.6 0.6 0.6];
face_color = [0.95 0.95 0.95]
plot_shell_deform(mirror, magn, show_boundary, mesh_color,face_color,export_file)
hold off

hold on
mirror = geom;
mirror.xyz = geom.xyz .* [-1 -1 1]
show_boundary = 0;
mesh_color = [0.6 0.6 0.6];
face_color = [0.95 0.95 0.95]
plot_shell_deform(mirror, magn, show_boundary, mesh_color,face_color,export_file)
hold off

% hold on
% mirror = geom;
% mirror.xyz = geom.xyz .* [-1 -1 -1]
% show_boundary = 0;
% mesh_color = [0.6 0.6 0.6];
% face_color = [0.95 0.95 0.95]
% plot_shell_deform(mirror, magn, show_boundary, mesh_color,face_color,export_file)
% hold off
% 
% hold on
% mirror = geom;
% mirror.xyz = geom.xyz .* [1 -1 -1]
% show_boundary = 0;
% mesh_color = [0.6 0.6 0.6];
% face_color = [0.95 0.95 0.95]
% plot_shell_deform(mirror, magn, show_boundary, mesh_color,face_color,export_file)
% hold off
% 
% hold on
% mirror = geom;
% mirror.xyz = geom.xyz .* [-1 1 -1]
% show_boundary = 0;
% mesh_color = [0.6 0.6 0.6];
% face_color = [0.95 0.95 0.95]
% plot_shell_deform(mirror, magn, show_boundary, mesh_color,face_color,export_file)
% hold off
% 
% hold on
% mirror = geom;
% mirror.xyz = geom.xyz .* [1 1 -1]
% show_boundary = 0;
% mesh_color = [0.6 0.6 0.6];
% face_color = [0.95 0.95 0.95]
% plot_shell_deform(mirror, magn, show_boundary, mesh_color,face_color,export_file)
% hold off


hold on
export_file = 0;
show_boundary = 1;
mesh_color = [0.3 0.3 0.3];
face_color = [0.8 0.8 0.8]
plot_shell_deform(geom, magn, show_boundary, mesh_color,face_color,export_file)
hold off


%{
magn = 0 * FEM.L * 1/max(vecnorm(geom.U_nodal(:,1:3),2,2));
hold on
show_boundary = 1;
mesh_color = [0.3 0.3 0.3];
face_color = 'none'
plot_shell_deform(geom, magn, show_boundary, mesh_color,face_color)
hold off
%}


%{
magn = 0;
q = quiver3(geom.xyz(:,1), geom.xyz(:,2), geom.xyz(:,3), ...
            geom.F_nodal(:,1), geom.F_nodal(:,2), geom.F_nodal(:,3), ...
            3, 'ShowArrowHead', 'off');
hold on
export_file = 1;
show_boundary = 1;
mesh_color = [0.6 0.6 0.6];
face_color = [0.95 0.95 0.95];
plot_shell_deform(geom, magn, show_boundary, mesh_color,face_color,export_file)
hold off
%}


% %{
    filename = 'cylinder_plot_output'; 
    % view(90, 0);
        exportgraphics(gcf, [filename '.png'], 'ContentType', 'image', 'Resolution', 600);
        exportgraphics(gcf, [filename '.emf'], 'ContentType', 'vector');
        fprintf('Saved %s.png and %s.emf\n', filename, filename);
        %}
