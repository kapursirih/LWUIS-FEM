function [dA_recap] = func_dA(x_n)
% (shape function) - OK
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta

% gauss point
r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
dA_recap=zeros(1,size(gs,1));

% looping for Bm Bb
for loop=1:size(gs,1)
  
  % xi & eta; get xi & eta coordinate-i from gauss point list
  s=gs(loop,1); t=gs(loop,2);
  
  % a_1 & a_2 (eq. 4); size=3x1; covariant base
  a_1=(dN_s(t)*x_n).'; 
  a_2=(dN_t(s)*x_n).';
  
  % a (eq. 7) size=2x2; metric tensor
  a=[dot(a_1,a_1) dot(a_1,a_2);
     dot(a_2,a_1) dot(a_2,a_2)];
  
  % dA(eq.9) root of determinant of metric tensor a, if it calculate on gauss point, it is equal to the part of area element
  dA=sqrt(det(a));
 
  dA_recap(:,loop)=dA;
end

