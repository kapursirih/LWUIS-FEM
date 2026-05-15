
% %{
hold on
deform_magn = 1;
geom.xyz_deform = geom.xyz + geom.U_nodal(:,1:3) * deform_magn;

scale = 1;
magn = scale / max(abs(vecnorm(geom.F_nodal(:,1:3),2,2)));
geom.F_load = magn * geom.F_nodal(:,1:3);

% Add 'AutoScaleFactor' to each quiver3 command
geom.quiver = geom.xyz_deform - geom.F_load;
quiver3(geom.quiver(:,1),geom.quiver(:,2),geom.quiver(:,3), ...
    geom.F_load(:,1),geom.F_load(:,2),geom.F_load(:,3), ...
    0, 'b', 'LineWidth', 1, 'MaxHeadSize', 0.3);
hold off
%}