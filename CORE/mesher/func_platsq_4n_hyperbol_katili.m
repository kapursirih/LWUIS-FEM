%{
clear
clc
close all
a=10
b=10
mesh=8
RStype=[
1 0 0 0 0 0
1 0 0 0 0 0
1 0 0 0 0 0
1 0 0 0 0 0]
ndof=6;

[nodeID,node,EL,RS,RSmap,norm]=trial(a,b,mesh,RStype,ndof)

trisurf(EL,node(:,1),node(:,2),node(:,3))
hold on
quiver3(node(:,1),node(:,2),node(:,3),norm(:,1),norm(:,2),norm(:,3))
hold off
axis equal
%}

function [nodeID,node,EL,RS,RSmap,norm]=func_platsq_4n_hyperbol_katili(a,b,mesh,RStype,ndof)


% anonymous functions
z=@(x,y) b/a^2.*x.*y
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
n=@(x,y) [-y -x (a^2./b).*x.^0]./(x.^2.+y.^2.+(a.^2./b).^2).^0.5;

x_i  =[-a -a b
       a -a -b
       a a b
       -a a -b]; % example of coordinate of
     
     
[Y,X] = meshgrid(linspace(-1,1,mesh+1))*a;
Z=z(X(:),Y(:));

node=[X(:) Y(:) Z(:)];
norm=n(X(:),Y(:));
nodeID=reshape(1:size(node,1),mesh+1,mesh+1);

EL=zeros((mesh)^2,4);
loop=0;
for j=1:mesh
    for i=1:mesh
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

%% generate restrain
RSmap=zeros([size(X),ndof]);
for i=1:ndof 
    if RStype(1,i)==1
        RSmap(:,1,i)=RStype(1,i); % bottom
    end
    if RStype(2,i)==1
        RSmap(end,:,i)=RStype(2,i); % right
    end
    if RStype(3,i)==1
        RSmap(:,end,i)=RStype(3,i); % up
    end
    if RStype(4,i)==1
        RSmap(1,:,i)=RStype(4,i); % left
    end
end
RS=[nodeID(:) reshape(RSmap,[],ndof)];
end