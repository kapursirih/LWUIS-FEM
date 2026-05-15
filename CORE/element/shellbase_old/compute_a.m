
function [a_tld_sub1,a_tld_sub2,a_tld_sup1,a_tld_sup2,...
          a_full,dA_full]=compute_a(gs,x_n)

%% compute normal vector n, area dA, metric tensor a
% gauss at corner node
% gs_corners=[-1 -1; 1 -1; 1 1; -1 1];

% (shape function)
dN_s = @(t) 1/4 * [(-1+t), (1-t), (1+t), (-1-t)];
dN_t = @(s) 1/4 * [(-1+s), (-1-s), (1+s), (1-s)];

% gauss list xi and eta at corner node
s_list = gs(:, 1);
t_list = gs(:, 2);

% Calculate a_tile_subscript1 and a_tilde_subscript2
a_tld_sub1 = (dN_s(t_list) * x_n).';
a_tld_sub2 = (dN_t(s_list) * x_n).';

% Precompute dot products
a11 = dot(a_tld_sub1, a_tld_sub1, 1);  % a1·a1
a12 = dot(a_tld_sub1, a_tld_sub2, 1);  % a1·a2
a21 = dot(a_tld_sub2, a_tld_sub1, 1);  % a2·a1
a22 = dot(a_tld_sub2, a_tld_sub2, 1);  % a2·a2

% Construct the metric tensor a
a_full = permute(cat(3, [a11.' a12.'], [a21.' a22.']),[3 2 1]);


% construct a_tilde_superscript
a_tld_sup=zeros(3,2,4);
a_tld_sup1=zeros(3,4);
a_tld_sup2=zeros(3,4);
for loop=1:4
  a_tld_sup(:,:,loop)=[a_tld_sub1(:,loop) a_tld_sub2(:,loop)]/a_full(:,:,loop);
  a_tld_sup1(:,loop)=a_tld_sup(:,1,loop);
  a_tld_sup2(:,loop)=a_tld_sup(:,2,loop);
end

% Compute determinant (dA) for each Gauss point
dA_full = sqrt(a11 .* a22 - a12 .* a21);  % dA = sqrt(a11 * a22 - a12 * a21)



