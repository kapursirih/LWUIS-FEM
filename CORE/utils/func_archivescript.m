function func_archivescript(result_table, script_name)
    % Stop profiling and retrieve profiling information
    profile off;
    profInfo = profile('info');

    % Use the provided script name as the main folder name
    archive_folder = script_name;
    if ~isfolder(archive_folder)
        mkdir(archive_folder);
    end

    % Create a timestamped subfolder inside the main folder
    timestamp = datestr(now, 'yyyymmdd_HHMMSS');
    subfolder = fullfile(archive_folder, ['archive_' timestamp]);
    if ~isfolder(subfolder)
        mkdir(subfolder);
    end

    % Get MATLAB root directory to exclude built-in functions
    matlabRoot = matlabroot;

    % Iterate through the profiling function table to copy custom scripts
    for i = 1:length(profInfo.FunctionTable)
        % Get the file path from the profiling data
        filePath = profInfo.FunctionTable(i).FileName;

        % Check if the file exists and is not part of MATLAB's built-in library
        if isfile(filePath) && ~startsWith(filePath, matlabRoot)
            % Extract the file name and extension
            [~, fileName, fileExt] = fileparts(filePath);

            % Copy the file to the timestamped subfolder
            copyfile(filePath, fullfile(subfolder, [fileName, fileExt]));
        end
    end

    % Save the variable 'result_table' in the timestamped subfolder
    try
        writetable(result_table, fullfile(subfolder, 'archive.xlsx')); % Save as .xlsx file
        disp(['Variable has been saved in .xlsx formats in folder: ', subfolder]);
    catch ME
        warning('Failed to save variable : %s', ME.message);
    end

    % Display the location of the archived files
    disp(['Custom scripts have been archived to folder: ', subfolder]);
end
