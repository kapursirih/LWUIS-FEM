function [nk]=compute_nk(n_corners)
% n_corners = normal on corners point 


% index
i=[1 2 3 4]; j=[2 3 4 1]; % k=[5 6 7 8];

% normal vector on mid of k side (slide MITC pg 20)
nk=1/2*(n_corners(:,i)+n_corners(:,j));

end