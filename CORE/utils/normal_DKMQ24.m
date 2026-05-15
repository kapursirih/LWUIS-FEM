% clear
% clc
% % example of element's coordinate
% x_n  =[0 3 4
%   6 2 3
%   9 6 2
%   3 10 1]; 
% n_e = trial(x_n)


function n_e = normal_DKMQ24(x_n)

% (shape function) - OK
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
Ngm=@(s,t) 1/2*[1-t 0 1+t 0; 0 1+s 0 1-s];

% preallocation before looping (edge point) - OK
gs=[-1 -1; 1 -1; 1 1; -1 1];
%looping for vector normal n on edge point
for loop=1:size(gs,1)
  % xi & eta; get xi & eta coordinate-i from gauss point list
  s=gs(loop,1); t=gs(loop,2);
  
  % a_1 & a_2 (eq. 4); size=3x1; covariant base
  a_1=(dN_s(t)*x_n).'; a_2=(dN_t(s)*x_n).';
  
  % a (eq. 7) size=2x2; metric tensor
  a=[dot(a_1,a_1) dot(a_1,a_2);
    dot(a_2,a_1) dot(a_2,a_2)];
  
  % dA(eq.9) root of determinant of metric tensor a, if it calculate on gauss point, it is equal to the part of area element
  dA=sqrt(det(a));
  
  % vector n_edge (eq.5) size=3x1; normal vector unit on edge (node)
  n_i(:,loop)=cross(a_1,a_2)/dA;
  
  % vector n_edge recap
  n_e(loop,:)=n_i(:,loop).';
end
end