function tf = func_askYesNo(question, default)
    %FUNC_ASKYESNO Prompt the user with a yes/no question.
    %   TF = FUNC_ASKYESNO(QUESTION, DEFAULT) displays QUESTION in the 
    %   Command Window and waits for the user to respond. It returns TRUE 
    %   if the response is 'y' or 'yes', and FALSE otherwise. 
    %
    %   If the user presses Enter without typing anything, the value of 
    %   DEFAULT is used instead.

    % If only QUESTION is provided (no DEFAULT specified),
    % use false (no) as the default answer
    if nargin < 2
        default = true; % default answer is "yes"
    end

    % Create the prompt string, e.g., "Do you want to continue? [Y/N]: "
    prompt = sprintf('%s [Y/N]: ', question); 
    
    % Read user input as a string, trim whitespace, and convert to lowercase
    resp = strtrim(lower(input(prompt, 's')));
    
    % If the user presses Enter (empty response), use the default value
    if isempty(resp)
        tf = default;
        if ~default
            disp('No input provided. Defaulting to NO.');
        else
            disp('No input provided. Defaulting to YES.');
        end
    else
        % Otherwise, return true if the response is 'y' or 'yes'
        tf = any(strcmp(resp, {'y','yes'}));
    end
end
