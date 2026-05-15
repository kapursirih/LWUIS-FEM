function save_execution_files(destinationFolder)
    % SAVE_EXECUTION_FILES Saves all scripts and functions used in the last execution
    % to a specified folder.
    %
    % Usage:
    %   save_execution_files(destinationFolder)
    %
    % Parameters:
    %   destinationFolder - The folder where the files will be saved. If it does not
    %                       exist, it will be created.

    if nargin < 1
        % Default folder if none provided
        destinationFolder = ['duplicated_files_' datestr(now, 'yyyymmdd_HHMMSS')];
    end
    
    % Ensure destination folder exists
    if ~isfolder(destinationFolder)
        mkdir(destinationFolder);
    end

    % Start the profiler to capture all executed scripts and functions
    profile on;
    disp('Running your script...');
    
    % Prompt the user to run their script
    disp('Please run your main script now. Press ENTER when done.');
    pause; % Wait for the user to finish running their script

    % Stop the profiler and get information
    profile off;
    profInfo = profile('info');
    files = {profInfo.FunctionTable.FileName};

    % Include the main script explicitly (if necessary)
    mainScript = input('Enter the name of your main script (with extension): ', 's');
    if ~ismember(fullfile(pwd, mainScript), files)
        files{end+1} = fullfile(pwd, mainScript); % Add the main script
    end

    % Copy each file to the destination folder
    for i = 1:length(files)
        if isfile(files{i}) % Check if it is a valid file
            [~, name, ext] = fileparts(files{i});
            destFile = fullfile(destinationFolder, [name ext]);
            copyfile(files{i}, destFile);
        end
    end

    disp(['All executed files have been saved to: ', destinationFolder]);
end
