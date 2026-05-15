function S = func_packStruct(S, varargin)
    % If first argument is not a struct, start with empty
    if ~isstruct(S)
        varargin = [{S} varargin];  % shift arguments
        S = struct();
        offset = 0;
    else
        offset = 1; % first arg is struct
    end
    
    for k = 1:numel(varargin)
        name = inputname(k+offset);
        S.(name) = varargin{k};  % replace if exists, add if not
    end
end