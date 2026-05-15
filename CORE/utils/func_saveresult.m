function func_saveresult(result_table, current_filename)


% Extract the script file's directory, name, and extension
[defaultpath, defaultname, ~] = fileparts(current_filename);

% Replace the name
% defaultname='archive';

% Get the current date and time in a specific format
timestamp = datestr(now, 'yyyymmdd_HHMMSS');

% Construct the new folder name and path
name_timestamp = [defaultname, '_', timestamp];
newpath = fullfile(defaultpath, defaultname);

% Create the new folder
if ~isfolder(newpath)
  mkdir(newpath);
end

% Create the .mat filename
mat_filename = fullfile(newpath, [name_timestamp, '.mat']);

% Save the results to the .mat file
save(mat_filename, 'result_table', 'timestamp');

% Create the .xlsx filename
xlsx_filename = fullfile(newpath, [name_timestamp, '.xlsx']);

% Save the table to an Excel file
writetable(result_table, xlsx_filename);

% Copy the main script to the new folder
try
  script_destination = fullfile(newpath, [name_timestamp, '.m']);
  copyfile([current_filename,'.m'],script_destination);
  fprintf('Main script copied to: %s\n', script_destination);
catch ME
  warning('Failed to copy main script: %s', ME.message);
end

% Notify the user of result location
fprintf('Results saved in folder: %s\n', newpath);

end
