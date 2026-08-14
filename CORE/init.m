restoredefaultpath

% Define the base directory (can be current script's directory or project root)
baseDir=fileparts(mfilename('fullpath'));
% baseDir = fileparts(subbaseDir);  % Gets the directory of the running script

dirs=strcat(...
genpath(fullfile(baseDir,'element')),...
genpath(fullfile(baseDir,'mass')),...
genpath(fullfile(baseDir,'material')),...
genpath(fullfile(baseDir,'mesher')),...
genpath(fullfile(baseDir,'solver')),...
genpath(fullfile(baseDir,'utils')),...
genpath(fullfile(baseDir,'force')));



dirs = strsplit(dirs, pathsep);  % Split the directories by the path separator

% Step 2: Filter out directories that contain the exclude pattern
excludePattern = 'exclude';  % You can adjust this pattern as needed
dirs = dirs(~contains(dirs, excludePattern));

% Step 3: Add the filtered directories to MATLAB's search path
addpath(dirs{:});

% Display the directories that were added
disp('Added the following directories:');
disp(dirs.');