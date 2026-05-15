function [nodeID,node,EL,RS,norm]=func_platsq_4n_hook(b,R1,R2,mesh,RStype,ndof,m)
%twisted beam generated based on function as follow paper

% function input
% R        : radius of scordelis
% L        : length of scordelis plate
% Nt        : mesh on angle
% NL        : mesh on length
% RStype    : boundary element ( down-right-up-left)
% ndof      : number of degree of freedom

% R1=14
% R2=46
% b=20

ELnode=4; % number of node in 1 element
sp=1; % element split, square=1 triangle=2

n_0=mesh;
n_1=mesh*m(1);
n_2=mesh*m(2);


alp=60/180*pi();

tht1=linspace(0,-alp,n_1+1);
x1=-R1*sin(tht1);
y1=R1*cos(tht1);

xb=(R1+R2)*sin(alp);
yb=(R1+R2)*cos(alp);

tht2=linspace(-alp,pi()/2,n_2+1);
x2=xb+R2*sin(tht2);
y2=yb-R2*cos(tht2);

x=[x1 x2(2:end)];
y=[y1 y2(2:end)];
tht=[tht1 tht2(2:end)];

z_list=linspace(-b/2,b/2,n_0+1);


% generate for node matrix
loop=0; node=zeros((n_0+1)*(n_2+n_1+1),3); nodeID=zeros(n_2+n_1+1,n_0+1); %loop preparation
for j=1:n_0+1
  for i=1:n_2+n_1+1
    loop=loop+1;
    node(loop,:)=[x(i) y(i) z_list(j)]; % node coordinate [x,y,z]
    norm(loop,:)=[-sin(tht(i)) cos(tht(i)) 0];
    nodeID(i,j)=loop; %node ID mapping, i=theta mesh, j=length mesh
  end
end

% scatter3(node(:,1),node(:,2),node(:,3))
% axis equal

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