function [n_full,dA_full,a_tld_sup_full]=shell_n(x_n)

dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta

%looping for vector normal n on gauss point
r=1/sqrt(3);
gs=[-r -r; r -r; r r; -r r];
n_full=zeros(3,4);
dA_full=zeros(4,1);
a_tld_sup_full=zeros(3,2,4);
for loop=1:size(gs,1)
  
  % xi & eta; get xi & eta coordinate-i from gauss point list
  s=gs(loop,1); t=gs(loop,2);
  
  % a_1 & a_2 (eq. 4); size=3x1; covariant base
  a_tld_sub1 = (dN_s(t)*x_n).';
  a_tld_sub2 = (dN_t(s)*x_n).';
  
  a11 = dot(a_tld_sub1, a_tld_sub1, 1);  % a1·a1
  a12 = dot(a_tld_sub1, a_tld_sub2, 1);  % a1·a2
  a21 = dot(a_tld_sub2, a_tld_sub1, 1);  % a2·a1
  a22 = dot(a_tld_sub2, a_tld_sub2, 1);  % a2·a2
  
  % a (eq. 7) size=2x2; metric tensor
  a = [a11 a12; a21 a22];
  
  % a_tilde_supersript
  a_tld_sup = [a_tld_sub1 a_tld_sub2]/a;
  a_tld_sup_full(:,:,loop) = a_tld_sup;
  
  % dA(eq.9) root of determinant of metric tensor a, if it calculate on gauss point, it is equal to the part of area element
  dA = (a11 .* a22 - a12 .* a21) .^ 0.5;  % dA = sqrt(a11 * a22 - a12 * a21)
  dA_full(loop) = dA;
  
  % vector n_edge (eq.5) size=3x1; normal vector unit on edge (node)
  n = cross(a_tld_sub1,a_tld_sub2)/dA;
  n_full(:,loop) = n;
  
end
end