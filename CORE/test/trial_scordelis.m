clear
clc

Nt=8;
NL=8;
b=3;
L=3;
ndof=6;

RStype=[1 0 0 0 0 0 0
  0 1 0 0 0 0 0
  0 0 1 0 0 0 0
  0 0 0 1 0 0 0];

[nodeID,node,EL,RS]=func_platsq_4n_scordelis(b,L,Nt,NL,RStype,ndof);
trisurf(EL,node(:,1),node(:,2),node(:,3));
axis equal


function [nodeID,node,EL,RS]=func_platsq_4n_scordelis(R,L,Nt,NL,RStype,ndof)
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
theta_list=linspace(50/180*pi(),pi()/2,Nt+1); % theta value from 50deg to 90deg based on Nt mesh
L_list=linspace(0,L,NL+1); % length value from 0 to L based on NL mesh

% generate for node matrix
loop=0; node=zeros((Nt+1)*(NL+1),3); nodeID=zeros(Nt+1,NL+1); %loop preparation
for i=1:Nt+1
  for j=1:NL+1
    loop=loop+1;
  theta=theta_list(i); % get theta value on index-i
  L=L_list(j); % get length value on index-i
  node(loop,:)=[R*cos(theta) L R*sin(theta)]; % node coordinate [x,y,z]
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
RSmap=zeros((NL+1),(Nt+1),ndof);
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


function [nodeID,node,EL,RS]=func_platsq_3n_scordelis(R,L,Nt,NL,RStype,ndof)
% function input
% R        : radius of scordelis
% L        : length of scordelis plate
% Nt        : mesh on angle
% NL        : mesh on length
% RStype    : boundary element ( down-right-up-left)
% ndof      : number of degree of freedom

ELnode=3; % number of node in 1 element
sp=2; % element split, square=1 triangle=2
theta_list=linspace(50/180*pi(),pi()/2,Nt+1); % theta value from 50deg to 90deg based on Nt mesh
L_list=linspace(0,L,NL+1); % length value from 0 to L based on NL mesh

% generate for node matrix
loop=0; node=zeros((Nt+1)*(NL+1),3); nodeID=zeros(Nt+1,NL+1); %loop preparation
for i=1:Nt+1
  for j=1:NL+1
    loop=loop+1;
  theta=theta_list(i); % get theta value on index-i
  L=L_list(j); % get length value on index-i
  node(loop,:)=[R*cos(theta) L R*sin(theta)]; % node coordinate [x,y,z]
  nodeID(i,j)=loop; %node ID mapping, i=theta mesh, j=length mesh
  end
end

% generate element
EL=zeros(Nt*NL*sp,ELnode); loop=0;
for j=1:NL
    for i=1:Nt
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1)]; %element connectivity (i,j)->(i+1,j)->(i+1,j+1)
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j+1) nodeID(i,j+1)]; %element connectivity (i,j)->(i+1,j+1)->(i,j+1)
    end
end

% generate restrain
RSmap=zeros((NL+1),(Nt+1),ndof);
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
