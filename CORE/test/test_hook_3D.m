clear
clc

mesh=4;
b=20;
R1=14;
R2=46
ndof=6;

RStype=[1 0 0 0 0 0 0
  0 1 0 0 0 0 0
  0 0 1 0 0 0 0
  0 0 0 1 0 0 0];

[nodeID,node,EL,RS]=func_platsq_4n_hook(b,R1,R2,mesh,RStype,ndof);
trisurf(EL,node(:,1),node(:,2),node(:,3));
axis equal


function [nodeID,node,EL,RS]=func_platsq_4n_hook(b,R1,R2,mesh,RStype,ndof)
%twisted beam generated based on function as follow paper

% function input
% R        : radius of scordelis
% L        : length of scordelis plate
% Nt        : mesh on angle
% NL        : mesh on length
% RStype    : boundary element ( down-right-up-left)
% ndof      : number of degree of freedom

ELnode=4; % number of node in 1 element
sp=1; % element split, square=1 triangle=2

n_0=mesh
n_1=mesh*2
n_2=mesh*3


theta2=150/180*pi();
theta1=theta2-pi()/2;
angle2=linspace(pi(),pi()-theta2,n_2+1);
angle1=linspace(-theta1-pi()/2,-pi()/2,n_1+1); angle1(1)=[];

x0=[R2 R2+R2*cos(pi()-theta2)-R1*cos(-theta1-pi()/2)];
y0=[0   0+R2*sin(pi()-theta2)-R1*sin(-theta1-pi()/2)];

x=[R2*cos(angle2)+x0(1) R1*cos(angle1)+x0(2)];
y=[R2*sin(angle2)+y0(1) R1*sin(angle1)+y0(2)];

z_list=linspace(0,b,n_0+1);


% generate for node matrix
loop=0; node=zeros((n_0+1)*(n_2+n_1+1),3); nodeID=zeros(n_0+1,n_2+n_1+1); %loop preparation
for j=1:n_2+n_1+1
  for i=1:n_0+1
    loop=loop+1;
    node(loop,:)=[x(j) y(j) z_list(i)]; % node coordinate [x,y,z]
    nodeID(i,j)=loop; %node ID mapping, i=theta mesh, j=length mesh
  end
end

scatter3(node(:,1),node(:,2),node(:,3))
axis equal

% generate element (n0 x (n1+n2))
EL=zeros((n_2+n_1)*n_0*sp,ELnode); loop=0; %loop preparation
for j=1:(n_2+n_1)
  for i=1:n_0
    loop=loop+1;
    EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)]; %element connectivity (i,j)->(i+1,j)->(i+1,j+1)->(i,j+1)
  end
end

% generate restrain
RSmap=zeros((n_0+1),(n_2+n_1+1),ndof);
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

