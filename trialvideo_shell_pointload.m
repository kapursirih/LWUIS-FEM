mirror= [
     1 1 1
     % 1 1 -1
     % 1 -1 1
     % 1 -1 -1
     % -1 1 1
     % -1 1 -1
     % -1 -1 1
     % -1 -1 -1
    ];

replica = geom;
plotset.mesh_color = [0.5 0.5 0.5];
plotset.mesh_alpha = 1;
plotset.face_color = [0.9 0.9 0.9];
plotset.face_alpha = 1;
plotset.window_size = [800, 600];
plotset.magn = 0.5;
% plotset.arrow_scale = 0.6;


hFig = figure('Color', 'w', 'Tag', 'myplot', 'Name', 'surface plot');

% --- Add these lines to hide the UI ---
hFig.MenuBar = 'none';       % Removes File, Edit, View, etc.
hFig.ToolBar = 'none';      % Removes the main toolbar (Save, Zoom, Pan)
ax = gca;                   % Get current axes
ax.Toolbar.Visible = 'off'; % Removes the small hover-over icons in the corner
azimuth = 135;
elevation = 25;
view(azimuth, elevation);

for idx = 1:size(mirror,1)
    replica.xyz = geom.xyz .* mirror(idx,:)
        replica.F_nodal(:,1:3) = geom.F_nodal(:,1:3) .* mirror(idx,:)
    hold on
plot_shell_pointload(replica, plotset)
hold off

end

% --- THE FIX: Force 3D rotation to be active ---
rotate3d on;


%%  --- 2. Video Writer Setup ---
videoFileName = 'ShellModel_Rotation.mp4';
myVideo = VideoWriter(videoFileName, 'MPEG-4'); % 'MPEG-4' is standard. Use 'Uncompressed AVI' if it fails.
myVideo.FrameRate = 60;  % Playback speed (Frames per second)
open(myVideo);

% --- 3. Animation and Recording Loop ---
disp('Recording video...');
n_loop = 1;
for loop=1:n_loop
for delt_azimuth = 0:0.25:180 % Step by 2 degrees for faster rendering
    offset = -90;
    view(azimuth + delt_azimuth+offset, elevation); 
    drawnow;

    % Capture the current figure window
    frame = getframe(hFig); 

    % Write the frame to the video file
    writeVideo(myVideo, frame);
end
end

% --- 4. Clean up ---
close(myVideo);
disp(['Video saved as ', videoFileName]);
%}




%{
    filename = 'cylinder_plot_output'; 
    % view(90, 0);
        exportgraphics(gcf, [filename '.png'], 'ContentType', 'image', 'Resolution', 600);
        exportgraphics(gcf, [filename '.emf'], 'ContentType', 'vector');
        fprintf('Saved %s.png and %s.emf\n', filename, filename);
        %}
