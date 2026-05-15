%{
clear
clc
Lx=80
Ly=20
Nx=4
Ny=3
ndof=6
theta=1/2*pi()
RStype=[1 0 0 0 0 0 0
  0 1 0 0 0 0 0
  0 0 1 0 0 0 0
  0 0 0 1 0 0 0
  ]

[nodeID,node,EL,RS]=trial(Lx,Ly,Nx,Ny,RStype,ndof,theta)
%}

function [nodeID,node,EL,RS]=func_platsq_4n_twist(Lx,Ly,Nx,Nz,RStype,ndof,theta)

% function input
% Lx        : panjang pelat arah x
% Ly        : lebar pelat arah y
% nx        : segmentasi mesh arah x
% ny        : segmentasi mesh arah y
% RStype    : boundary element ( down-left-up-right)
% un        : jumlah degree of freedom
% theta     : skew angle transformation

%% input inside function
ELnode=4; %1 element = xx node
sp=1; % split, square=1

%% node koordinat x y

% center line of twisted
nodeID=reshape(1:(Nz+1)*(Nx+1),(Nx+1),(Nz+1));
[node_z,nodex]=meshgrid((-1/2:1/Nz:1/2)*Ly,(-1/2:1/Nx:1/2)*Lx);
node_y=nodex*0;
node=[nodex(:) node_y(:) node_z(:)];

% ai=theta;
for i=1:size(node,1)
  yi=node(i,2); zi=node(i,3); % extract coordinate y
  ai=theta*node(i,1)/Lx+theta/2; % ambil theta(x)
  yz = [cos(ai) -sin(ai); sin(ai) cos(ai)]*[yi;zi];
  node(i,2)=yz(1);
  node(i,3)=yz(2);
end

 scatter3(node(:,1),node(:,2),node(:,3));
 hold on
  
%  scatter3(node(:,1),node(:,2),node(:,3));
%  hold off
% axis equal

% generate data matriks element
EL=zeros(Nz*Nx*sp,ELnode); loop=0;
for j=1:Nz
    for i=1:Nx
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

%% generate restrain
RSmap=zeros((Nx+1),(Nz+1),ndof);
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

%% Plot
%{
for i=1:size(EL,1)
    for j=1:size(EL,2)-1
    xl=[node(EL(i,j),1) node(EL(i,j+1),1)];
    yl=[node(EL(i,j),2) node(EL(i,j+1),2)];
    plot(xl,yl);
    hold on
    end
    xl=[node(EL(i,j+1),1) node(EL(i,1),1)];
    yl=[node(EL(i,j+1),2) node(EL(i,1),2)];
    plot(xl,yl);
end
hold off
surf(nodex,nodey,RSmap(:,:,3))
%}
end

