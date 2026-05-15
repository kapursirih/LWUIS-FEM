function func_savesurfplottest(fig,EL, node,nodeID, displacement,scaling,n_avg)
% FUNC_SAVESURFPLOT Visualizes and optionally saves a surface plot.
%
% Inputs:
%   EL          - Element connectivity matrix.
%   node        - Node coordinates (Nx3 matrix).
%   angle       - View angle for the plot.
%   n_avg       - Vector data for quiver plot (optional).
%   displacement - Displacement data to color the surface plot (Nx3 matrix or Nx1 vector).
%   filename    - Name of the file to save the plot as (optional).
%   foldername  - Name of the folder where the plot should be saved (optional).
%
% The function creates a surface plot and saves it based on the number of inputs:
% - If 3 inputs are provided, skip saving.
% - If 4 inputs are provided, save to the current folder.
% - If 5 inputs are provided, save to the specified folder.






% Create the surface plot
% fig = figure;

% Configure the figure size and position = [left, bottom, width, height]
fig.Position = [100, 100, 800, 800];

% Normalize displacement values for coloring (optional, based on the range of values)
cmap = flip(white(256),1); % Color map (e.g., jet, cool, hot, white)
colormap(cmap);  % apply cmap into colormap of surface plot


% Calculate the magnitude of displacement (or any other value you want)
% value = dot(displacement,n_avg,2);  % value based on displacement vector projected to normal vector
value = displacement(:,3);  % value based on vertical displacement vector

% limit of color axis
limval=max(abs(value)); % based on maximum of absolute value (displacement)
caxis([-limval limval]); % apply limit value into color axis


% Create the patch object with color data based on displacement magnitude
figplot = patch('Faces', EL, 'Vertices', node+displacement*scaling, ...
    'FaceAlpha', 1, ...
    'FaceColor', 'interp', ...
    'FaceLighting','gouraud', ...
    'EdgeLighting','gouraud', ...
    'EdgeColor', [0.25 0.25 0.25], ...
    'LineWidth',0.5, ...
    'LineStyle','none',...
    'CData', value);
  
  

% create the edge line plot of the surface
node_edge_ID = [nodeID(:,1).' nodeID(end,:) flip(nodeID(:,end)).' flip(nodeID(1,:))]; % get the ID
node_edge = node(node_edge_ID,:); %get the node
figplot2=plot3(node_edge(:,1),node_edge(:,2),node_edge(:,3),...
  'Color',[0.2 0.2 0.2], ...
  'LineWidth',1);

% draw the normal vector
if exist('n_avg', 'var') == 1
    quiver3(node(:,1), node(:,2), node(:,3), n_avg(:,1), n_avg(:,2), n_avg(:,3));
else
    disp('n_avg does not exist!');
% end


% Remove axes, grid, and box
axis off;
grid off;
box off;


% Other object configuration on the plot  
view([45,10]); % angle of 3D
axis equal; % ratio between axis is equal
xlabel('x'); ylabel('y'); zlabel('z'); % label of x y z axis
% colorbar % show the color bar

% Generate a sequential filename
figNum = numel(findobj('Type', 'figure')); % Count existing figures
filename = sprintf('figure%d', figNum);

% Save the figure as a .png file
saveas(gcf, filename, 'png'); % Save as PNG
end
