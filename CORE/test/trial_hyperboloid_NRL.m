clear
clc

mesh_y=8
mesh_x=mesh_y/2
Structype='HALF 5DOF'


[nodeID,node,EL,RStype,RS,RSmap,norm_]=trial(mesh_x,mesh_y,Structype);
trisurf(EL,node(:,1),node(:,2),node(:,3))

xlabel('x');ylabel('y');zlabel('z');
view(130,45);
axis equal
%}


function [nodeID,node,EL,RStype,RS,RSmap,norm]=trial(mesh_x,mesh_y,Structype)
% generate hyperbolic paraboloid with reference ko et al
% DABC corner point are cyclic rotation from D(-a,-b) A(a,-b) B(a,b) C(-a,b)
% half model only take part from D(0,-b) A(a,-b) B(a,b) C(0,b)

switch Structype
  case 'HALF 6DOF'
    a=0.5; b=1;
    x_trans=0; y_trans=b/2;
    
    RStype=[ % half model 6dof
      1 1 1 1 1 1 %DA
      0 0 0 0 0 0 %AB
      0 0 0 0 0 0 %BC
      1 0 0 0 1 1]; %CD   symmetry side on half model
    
  case 'HALF 5DOF'
    a=0.5; b=1;
    x_trans=0; y_trans=b/2;
    
    RStype=[ % half model 5DOF
      1 1 1 1 1 %DA
      0 0 0 0 0 %AB
      0 0 0 0 0 %BC
      1 0 0 0 1]; %CD   symmetry side
    
  case 'FULL 6DOF'
    a=1; b=1;
    x_trans=a/2; y_trans=b/2;
    
    RStype=[ % full model
      1 1 1 1 1 1 %DA
      0 0 0 0 0 0 %AB
      0 0 0 0 0 0 %BC
      0 0 0 0 0 0]; %CD
    
  case 'FULL 5DOF'
    a=1; b=1;
    x_trans=a/2; y_trans=b/2;
    
    RStype=[ % full model
      1 1 1 1 1 %DA
      0 0 0 0 0 %AB
      0 0 0 0 0 %BC
      0 0 0 0 0]; %CD
    
end

ndof=size(RStype,2);

% anonymous functions
z=@(x,y) y.^2-x.^2;
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
% P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
% dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
% dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
% dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
% dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
n=@(x,y) [2*x -2*y 1+x*0+y*0];


% node=zeros((mesh_x+1)*(mesh_y+1),3);
% nodemap=zeros((mesh_x+1),(mesh_y+1),3);
% [nodemap_y,nodemap_x] = meshgrid(linspace(-b,b,mesh_y+1),linspace(a-2*m*a,a,mesh_x+1));
% node(:,1)=nodemap_x(:);
% node(:,2)=nodemap_y(:);

[~,node,~,~,~,~]=func_platsq_4n_distort_incr_var1(ndof,mesh_x,mesh_y,a,b,RStype);
node(:,2)=node(:,2)-y_trans;
node(:,1)=node(:,1)-x_trans;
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

nodeID=reshape(1:size(node,1),mesh_x+1,mesh_y+1);

EL=zeros(mesh_x*mesh_y,4);
loop=0;
for j=1:mesh_y
  for i=1:mesh_x
    loop=loop+1;
    EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
  end
end

%% generate restrain
RSmap=zeros([mesh_x+1,mesh_y+1,ndof]);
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