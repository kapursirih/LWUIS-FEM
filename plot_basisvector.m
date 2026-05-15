% %{
function plot_basisvector(geom)

hFig = figure('Color', 'w');

% --- 2. PLOT ---
% figure('Color', 'w');
window_size = [800, 600];
set(gcf, 'Color', 'w');
set(gcf, 'Position', [100, 100, window_size(1), window_size(2)]);
azimuth = 135;
elevation = 25;
view(azimuth, elevation);

plotset.magn = 0;;
plotset.mesh_color = [0.3 0.3 0.3];
plotset.face_color = [0.9 0.9 0.9];
plotset.face_alpha = 0.5;
plotset.mesh_alpha = 1;


% Control the arrow size here (Default is roughly 0.9)
arrow_scale = 0.6;

geom.q_load = geom.F_nodal(:,1:3);
plot_shell_deform_v2(geom, plotset)

hold on
% Add 'AutoScaleFactor' to each quiver3 command
quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), ...
    geom.normal_ril(:,1),geom.normal_ril(:,2),geom.normal_ril(:,3), ...
    'AutoScaleFactor', arrow_scale, 'Color', 'b')

quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), ...
    geom.t1_vec(:,1),geom.t1_vec(:,2),geom.t1_vec(:,3), ...
    'AutoScaleFactor', arrow_scale, 'Color', 'r')

quiver3(geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3), ...
    geom.t2_vec(:,1),geom.t2_vec(:,2),geom.t2_vec(:,3), ...
    'AutoScaleFactor', arrow_scale, 'Color', 'g')
hold off

% --- 2. Video Writer Setup ---
videoFileName = 'shell_basisvector.mp4';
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

end
