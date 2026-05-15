clear
clc
close all
tic

x_n=[
  -5  -3  3
   4  -7  0
   7  8  -2
  -5 5  0];

%% shape function
N=@(s,t) 1/4*[(1-s).*(1-t) (1+s).*(1-t) (1+s).*(1+t) (1-s).*(1+t)]; % linear shape function (table 1)
% P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
Ngm=@(s,t) 1/2*[1-t 0 1+t 0; 0 1+s 0 1-s];

% preallocation
gs_edge=[-1 -1; 1 -1; 1 1; -1 1]; % corner node
% t_1=sz; t_2=sz;

s_list=gs_edge(:,1);
t_list=gs_edge(:,2);

a1=dN_s(t_list)*x_n;
a2=dN_t(s_list)*x_n;

a11=dot(a1,a1,2);
a12=dot(a1,a2,2);
a21=dot(a2,a1,2);
a22=dot(a2,a2,2);

a=[shiftdim(a11,-2) shiftdim(a12,-2)
  shiftdim(a21,-2) shiftdim(a22,-2)];

dA=(a(1,1,:).*a(2,2,:)-a(1,2,:).*a(2,1,:)).^0.5;

n=cross(a1,a2)./dA(:);



