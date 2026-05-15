function func_savesurfplot(angle,EL, node, n_avg, filename, foldername)
% FUNC_SAVESURFPLOT Visualizes and optionally saves a surface plot.
%
% Inputs:
%   EL          - Element connectivity matrix.
%   node        - Node coordinates (Nx3 matrix).
%   angle       - View angle for the plot.
%   n_avg       - Vector data for quiver plot.
%   filename    - Name of the file to save the plot as (optional).
%   foldername  - Name of the folder where the plot should be saved (optional).
%
% The function creates a surface plot and saves it based on the number of inputs:
% - If 3 inputs are provided, skip saving.
% - If 4 inputs are provided, save to the current folder.
% - If 5 inputs are provided, save to the specified folder.

% Create the surface plot
fig = figure;
figplot = patch('Faces', EL, 'Vertices', node, ...
    'FaceAlpha', 1, ...
    'FaceColor', [1 1 0.35], ...
    'EdgeColor', [0.75 0.75 0]);
  
figplot.CData=node;

view(angle);
axis equal;
xlabel('x');
ylabel('y');
zlabel('z');

% Plot the quiver if n_avg is provided
if exist('n_avg', 'var') == 1
    hold on;
    quiver3(node(:,1), node(:,2), node(:,3), n_avg(:,1), n_avg(:,2), n_avg(:,3));
    hold off;
else
    disp('n_avg does not exist!');
end


% Handle file saving based on the number of inputs
if nargin <= 4
    % Case 1: Only 3 inputs, skip saving
    disp('Skipping file save. Only less than 4 inputs provided.');
    
elseif nargin == 5 || nargin == 6
    % Case 2 & 3: 4 or 5 inputs, save the figure
    if isempty(filename)
        filename = 'fig.png';  % Default filename if not provided
    else
        filename = [filename, '.png'];
    end
    
    % Determine the folder for saving
    if nargin == 5
        % Case 2: Save to the current folder
        saveas(gcf, filename);
        disp(['Figure saved as: ', filename]);
        
    elseif nargin == 6
        % Case 3: Save to the specified folder
        if ~isfolder(foldername)
            mkdir(foldername);
        end
        saveas(gcf, fullfile(foldername, filename));
        disp(['Figure saved as: ', fullfile(foldername, filename)]);
    end
    
else
    % Case when more than 5 inputs are provided (unexpected input)
    disp('Error: Invalid number of inputs. Only 4, 5, or 6 inputs are allowed.');
end

end
