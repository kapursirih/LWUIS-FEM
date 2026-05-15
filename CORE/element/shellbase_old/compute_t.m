%{
type_n='0j'
n_full=[0 0 0 0
        1 0 2 0
        0 2 0 1
         ]
[t1_full,t2_full]=trial(type_n,n_full)
%}
function [t1_full,t2_full]=trial(type_n,n_full)
%% compute tangential vector t1

% Vector k (axis z)
k = [0 0 1].';

% Forced t1 if n==k
t1_default_direction = switch_t1(type_n);

% Cross product for all columns at once (dynamic for any column count)
cross_product_result = cross(n_full, repmat(k, 1, size(n_full, 2)));  

% Find columns where the cross product is zero (parallel to k)
parallel_to_k_indices = all(cross_product_result == 0, 1);

% Replace zero cross product columns with t1_default_direction
cross_product_result(:, parallel_to_k_indices) = repmat(t1_default_direction, 1, sum(parallel_to_k_indices));

% Normalize all vectors in the result
t1_full = cross_product_result ./ vecnorm(cross_product_result, 2, 1);

%%  compute tangential vector t2
t2_full=cross(n_full,t1_full,1);


end