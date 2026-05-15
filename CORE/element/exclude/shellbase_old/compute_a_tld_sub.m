function [a_tld_sub1,a_tld_sub2]=compute_a_tld_sub(x_n,gs_edge)

% Shape function derivatives (for s and t)
dN_s = @(t) 1/4 * [(-1+t), (1-t), (1+t), (-1-t)];
dN_t = @(s) 1/4 * [(-1+s), (-1-s), (1+s), (1-s)];

% Preallocate for corner nodes (Gauss points)
s_list = gs_edge(:, 1);
t_list = gs_edge(:, 2);

% Calculate a_tile_subscript1 and a_tilde_subscript2
a_tld_sub1 = dN_s(t_list) * x_n;
a_tld_sub2 = dN_t(s_list) * x_n;