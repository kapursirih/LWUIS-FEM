function RN=compute_shell_RN(n_node)

% separate nx ny nz from matrix n
nx = n_node(1,:);
ny = n_node(2,:);
nz = n_node(3,:);

% compute matrix RN
RN = zeros(3,3,4); % Preallocate for all Gauss points
for i = 1:4
  RN(:,:,i) = [
    0,    nz(i),  -ny(i)
    -nz(i),  0,    nx(i)
    ny(i), -nx(i),  0];
end
end