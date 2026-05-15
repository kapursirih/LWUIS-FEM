function [ID] = func_locate_node(xyz_target, xyz_data)

tol =1e-3;

sz = size(xyz_target,1);
ID = zeros(sz,1);
d_min = zeros(sz,1);
for idx = 1:size(xyz_target,1)
    xyz_target_idx = xyz_target(idx,:);
d = sqrt(sum((xyz_data-xyz_target_idx).^2,2));
[d_min(idx), ID(idx)] = min(d);

% check the tolerance
if d_min(idx) > tol
warning(['Closest node found (ID: %d) is %f units away, ' ...
         'exceeding the tolerance of %f.'], ID(idx), d_min(idx), tol);

end


end

end

