
function [nodeID,node,EL,RS,RSmap,norm]=func_platsq_4n_scordelis(R,L,Nt,NL,RStype,ndof)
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
theta_list=linspace(pi()/2,50/180*pi(),Nt+1); % theta value from 50deg to 90deg based on Nt mesh
L_list=linspace(0,L,NL+1); % length value from 0 to L based on NL mesh

% generate for node matrix
loop=0; 
node=zeros((Nt+1)*(NL+1),3); 
norm=zeros((Nt+1)*(NL+1),3); 
nodeID=zeros(Nt+1,NL+1); %loop preparation
for j=1:NL+1
  for i=1:Nt+1
    loop=loop+1;
    theta=theta_list(i); % get theta value on index-i
    L=L_list(j); % get length value on index-i
    node(loop,:)=[R*cos(theta) L R*sin(theta)]; % node coordinate [x,y,z]
    norm(loop,:)=[cos(theta) 0 sin(theta)];
    nodeID(i,j)=loop; %node ID mapping, i=theta mesh, j=length mesh
  end
end

% generate element
EL=zeros(Nt*NL*sp,ELnode); loop=0; %loop preparation
for j=1:NL
  for i=1:Nt
    loop=loop+1;
    EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)]; %element connectivity (i,j)->(i+1,j)->(i+1,j+1)->(i,j+1)
  end
end

% generate restrain
RSmap=zeros((Nt+1),(NL+1),ndof);
for i=1:ndof
  if RStype(1,i)==1
    RSmap(:,1,i)=RStype(1,i); % bottom y=0
  end
  if RStype(2,i)==1
    RSmap(end,:,i)=RStype(2,i); % right x=x_max
  end
  if RStype(3,i)==1
    RSmap(:,end,i)=RStype(3,i); % up y=y_max
  end
  if RStype(4,i)==1
    RSmap(1,:,i)=RStype(4,i); % left x=0
  end
end
RS=[nodeID(:) reshape(RSmap,[],ndof)];

end

