function unpackStruct(s)
%UNPACKSTRUCT Unpack struct fields into variables in the caller workspace
% Example:
%   out.force.fb = 1;
%   out.force.fd = 2;
%   out.force.fn = 3;
%   unpackStruct(out.force)
%   % now fb, fd, fn exist as variables

    fnames = fieldnames(s);
    for k = 1:numel(fnames)
        assignin('caller', fnames{k}, s.(fnames{k}));
    end
end