function jobs = func_generate_jobs(params)
% FUNC_GENERATE_JOBS Automatically creates a 1D array of all combinations
    
    fields = fieldnames(params);
    num_fields = length(fields);
    
    % Standardize into cell arrays
    lengths = zeros(1, num_fields);
    for i = 1:num_fields
        val = params.(fields{i});
        if ~iscell(val) && ~isstring(val)
            params.(fields{i}) = num2cell(val); 
        elseif isstring(val)
            params.(fields{i}) = cellstr(val); 
        end
        lengths(i) = length(params.(fields{i}));
    end
    
    % Create N-Dimensional Grid
    idx_grid = cell(1, num_fields);
    indices = arrayfun(@(x) 1:x, lengths, 'UniformOutput', false);
    [idx_grid{:}] = ndgrid(indices{:});
    
    % Flatten and build the job list
    total_jobs = numel(idx_grid{1});
    jobs(total_jobs) = struct(); 
    
    for j = 1:total_jobs
        for i = 1:num_fields
            field_name = fields{i};
            jobs(j).(field_name) = params.(field_name){idx_grid{i}(j)};
        end
    end
end