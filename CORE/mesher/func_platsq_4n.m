% Lx=100
% Ly=100
% Nx=4
% Ny=4
% ndof=3
% RStype=[1 0 0 %bottom
%         1 0 0 %right
%         1 0 1 %up (w & betax)
%         1 0 0] %left
% theta=60/180*pi()
% [nodeID,node,EL,RS]=trial_square(Lx,Ly,Nx,Ny,RStype,ndof,theta)
% 
% trimesh(EL,node(:,1),node(:,2),node(:,3))
% axis equal
% 
% 

function [nodeID,node,EL,RS]=func_platsq_4n(Lx,Ly,Nx,Ny,RStype,ndof,theta)
% function [nodeID,node,EL,RS]=func_platsq_4n(Lx,Ly,Nx,Ny,RStype,ndof,theta)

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
nodeID=reshape(1:(Ny+1)*(Nx+1),(Nx+1),(Ny+1)); % mapping sawah
[nodey,nodex]=meshgrid((0:1/Ny:1)*Ly,(0:1/Nx:1)*Lx);
node=[nodex(:),nodey(:) ];

% skew transformation
ky=cos(theta); ks=tan(theta);
node= ([1 ks; 0 1]*([1 0; 0 ky]*node.')).';
% node= ([1 ks; 0 1]*node.').';

% generate data matriks element
EL=zeros(Ny*Nx*sp,ELnode); loop=0;
for j=1:Ny
    for i=1:Nx
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

%% generate restrain
RSmap=zeros((Nx+1),(Ny+1),ndof);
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

node=[node zeros(size(node,1),1)];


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
