clear
clc

mesh=8; %mesh pada sisi_b x hook_R1 x hook R2 (nb x 2*nR1 x 3*nR3)
b=20; % arah b
R1=14; % arah R1
R2=46 % arah R2
ndof=6; % number of dof per node

RStype=[1 0 0 0 0 1 % arah sepanjang hook pada z=0 
  0 1 0 0 1 0  % arah sepanjang z pada titik A
  0 0 1 0 0 1  % arah sepanjang hook pada z=b
  0 0 0 1 1 0]; % arah sepanjang z pada perletakan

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

theta1=60/180*pi();
theta2=150/180*pi();

theta1_start=90/180*pi()
theta1_end=theta1_start-theta1

theta2_start=-theta1-pi()/2
theta2_end=theta2_start+theta2
angle1=linspace(theta1_start,theta1_end,n_1+1); 
% xc2=R1*cos(angle1(end)); yc2=R1*sin(angle1(end));

angle2=linspace(theta2_start,theta2_end,n_2+1);

x1=0; y1=0;
x2=R1*cos(angle1(end))-R2*cos(angle2(1))
y2=R1*sin(angle1(end))-R2*sin(angle2(1))
angle1(end)=[];

x=[R1*cos(angle1)+x1 R2*cos(angle2)+x2];
y=[R1*sin(angle1)+y1 R2*sin(angle2)+y2];

z_list=linspace(0,b,n_0+1);


% generate for node matrix
loop=0; node=zeros((n_0+1)*(n_2+n_1+1),3); nodeID=zeros(n_2+n_1+1,n_0+1); %loop preparation
for j=1:n_0+1
  for i=1:n_2+n_1+1
    loop=loop+1;
    node(loop,:)=[x(i) y(i) z_list(j)]; % node coordinate [x,y,z]
    nodeID(i,j)=loop; %node ID mapping, i=theta mesh, j=length mesh
  end
end

scatter3(node(:,1),node(:,2),node(:,3))
axis equal

% generate element (n0 x (n1+n2))
EL=zeros((n_2+n_1)*n_0*sp,ELnode); loop=0; %loop preparation
for j=1:(n_0)
  for i=1:(n_2+n_1)
    loop=loop+1;
    EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)]; %element connectivity (i,j)->(i+1,j)->(i+1,j+1)->(i,j+1)
  end
end

% generate restrain
RSmap=zeros((n_2+n_1+1),(n_0+1),ndof);
for i=1:ndof
  if RStype(1,i)==1
    RSmap(:,1,i)=RStype(1,i); % arah sepanjang hook pada z=0 
  end
  if RStype(2,i)==1
    RSmap(end,:,i)=RStype(2,i); % arah sepanjang z pada titik A
  end
  if RStype(3,i)==1
    RSmap(:,end,i)=RStype(3,i); % arah sepanjang hook pada z=b
  end
  if RStype(4,i)==1
    RSmap(1,:,i)=RStype(4,i); % arah sepanjang z pada perletakan
  end
end
RS=[nodeID(:) reshape(RSmap,[],ndof)];

end

