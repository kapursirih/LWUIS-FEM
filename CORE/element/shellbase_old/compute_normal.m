%{
clear;
clc;
close all;

x_n = [
  -5  -3  -1;
  4  -7  2;
  7  8  -3;
  -5  5  4
  ];
type_n='0i'

t1_forced=switch_t1(type_n)

[n,t1,t2,a1,a2]=trial(x_n,t1_forced);
%}
function [n,t1,t2,a_tld_sub1,a_tld_sub2]=trial(x_n,t1_forced)
% Shape function derivatives (for s and t)
dN_s = @(t) 1/4 * [(-1+t), (1-t), (1+t), (-1-t)];
dN_t = @(s) 1/4 * [(-1+s), (-1-s), (1+s), (1-s)];

% Preallocate for corner nodes (Gauss points)
gs_edge = [-1 -1; 1 -1; 1 1; -1 1];
s_list = gs_edge(:, 1);
t_list = gs_edge(:, 2);

% Calculate a_tile_subscript1 and a_tilde_subscript2
a_tld_sub1 = dN_s(t_list) * x_n;
a_tld_sub2 = dN_t(s_list) * x_n;

% Precompute dot products
a11 = dot(a_tld_sub1, a_tld_sub1, 2);  % a1·a1
a12 = dot(a_tld_sub1, a_tld_sub2, 2);  % a1·a2
a21 = dot(a_tld_sub2, a_tld_sub1, 2);  % a2·a1
a22 = dot(a_tld_sub2, a_tld_sub2, 2);  % a2·a2

% Construct the metric tensor a
a = permute(cat(3, [a11 a12], [a21 a22]),[3 2 1]);


% Compute determinant (dA) for each Gauss point
dA = sqrt(a11 .* a22 - a12 .* a21);  % dA = sqrt(a11 * a22 - a12 * a21)

% Compute cross product to get the normal vector
n = cross(a_tld_sub1, a_tld_sub2) ./ dA;  % Normal vector n = cross(a1, a2) / dA
nx = n(:,1);
ny = n(:,2);
nz = n(:,3);


% Compute t1
sz=zeros(4,3);
t1=sz;
for loop=1:4
  if  cross(n(loop,:),[0 0 1])==0
    t1(loop,:)=t1_forced;
  else
    t1(loop,:)=cross(n(loop,:),[0;0;1]);
  end
  t1(loop,:)=t1(loop,:)/vecnorm(t1(loop,:));
end

% compute t2
t2=cross(n,t1,2);

% compute a_tilde_superscript1 and a_tilde_superscript2
sz=zeros(4,3);
a_tld_sup1=sz; a_tld_sup2=sz;
for loop=1:4
a_tld_sup1(loop,:)=1/dA(loop)^2*(a22(loop)*a_tld_sub1(loop,:)-a12(loop)*a_tld_sub2(loop,:));
a_tld_sup2(loop,:)=1/dA(loop)^2*(-a21(loop)*a_tld_sub1(loop,:)+a11(loop)*a_tld_sub2(loop,:));
end

% compute matrix RN
RN = zeros(3,3,4); % Preallocate for all Gauss points
for i = 1:4
  RN(:,:,i) = [
    0,    -nz(i),  ny(i)
    nz(i),  0,    -nx(i)
    -ny(i), nx(i),  0];
end


end

 

