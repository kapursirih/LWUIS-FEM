clear
clc
L=100

mesh=4

distort=0.1
dn=L/mesh
a=1
b=1

[y,x]=meshgrid(linspace(0,L,mesh+1),linspace(0,L,mesh+1))



% anonymous functions
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta


x_i  =[-a -a b
       a -a -b
       a a b
       -a a -b]; % example of coordinate of
     
     
[gg_y,gg_x] = meshgrid(linspace(-1,1,mesh+1),linspace(-1,1,mesh-1));
gs=[reshape(gg_x,[],1) reshape(gg_y,[],1)]
for i=1:size(gs,1)
  s=gs(i,1); t=gs(i,2); % get xi and eta coordinate
  mesh_d(i,:)=(N(s,t)*x_i).';
end
gg_z=reshape(mesh_d(:,3),mesh-1,mesh+1)

x(2:end-1,:)=x(2:end-1,:)+gg_z*distort*L
surf(x,y,x*0)
