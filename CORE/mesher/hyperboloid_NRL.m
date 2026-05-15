%{
L=1
mesh_x=8
RStype=[
  0 0 0 0 0 0
  1 0 0 0 0 0
  0 1 0 0 0 0
  0 0 1 0 0 0]

ndof=6;
[nodeID,node,EL,RS,RSmap,norm_]=trial(L,mesh_x,RStype,ndof);
%}


function [nodeID,node,EL,RS,RSmap,norm]=hyperboloid_NRL(L,mesh_x,RStype,ndof)
% generate hyperbolic paraboloid with reference ko et al
% DABC corner point are cyclic rotation from D(-a,-b) A(a,-b) B(a,b) C(-a,b)
% half model only take part from D(0,-b) A(a,-b) B(a,b) C(0,b)

% anonymous functions
z=@(x,y) y.^2-x.^2;
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
% P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
% dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
% dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
% dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
% dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
n=@(x,y) [2*x -2*y 1+x*0+y*0];



m=0.5; % 1 for full model, 1/2 for half model
mesh_y=mesh_x/m;
a=L/2;
b=a;
x_i  =[ a-2*m*a -b
        a       -b
        a        b
        a-2*m*a  b]; % example of coordinate of

[gg_y,gg_x] = meshgrid(linspace(-1,1,mesh_y+1),linspace(-1,1,mesh_x+1));
gs=[reshape(gg_x,[],1) reshape(gg_y,[],1)];
sz=zeros(size(gs,1),2); node=sz;
for i=1:size(gs,1)
  s=gs(i,1); t=gs(i,2); % get xi and eta coordinate
  node(i,:)=(N(s,t)*x_i).';
end

node(:,3)=z(node(:,1),node(:,2));
X=node(:,1);
Y=node(:,2);
Z=node(:,3);

norm=n(X(:),Y(:));
norm=norm./sqrt(norm(:,1).^2+norm(:,2).^2+norm(:,3).^2);

norm_=reshape(norm,mesh_x+1,mesh_y+1,3);
norm_u=norm_(:,:,1);
norm_v=norm_(:,:,2);
norm_w=norm_(:,:,3);








nodeID=reshape(1:size(node,1),size(gg_x));

EL=zeros(mesh_x*mesh_y,4);
loop=0;
for j=1:mesh_y
    for i=1:mesh_x
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

%% generate restrain
RSmap=zeros([size(gg_x),ndof]);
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