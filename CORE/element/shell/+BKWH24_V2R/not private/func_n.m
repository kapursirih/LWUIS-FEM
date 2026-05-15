

function [n,dA]=func_n(xi,et,xp)

dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta

%looping for vector normal n on edge point
dA=zeros(length(xi),1);
n=zeros(3,length(xi));
for loop=1:length(xi)
 
  % a_1 & a_2 (eq. 4); size=3x1; covariant base
  a1=(dN_s(et(loop))*xp).';
  a2=(dN_t(xi(loop))*xp).';
  
  % a (eq. 7) size=2x2; metric tensor
  a=[dot(a1,a1) dot(a1,a2);
    dot(a2,a1) dot(a2,a2)];
  
  % dA(eq.9) root of determinant of metric tensor a, if it calculate on gauss point, it is equal to the part of area element
  dA(loop)=sqrt(det(a));
  
  % vector n_edge (eq.5) size=3x1; normal vector unit on edge (node)
  n(:,loop)=cross(a1,a2)/dA(loop);
end