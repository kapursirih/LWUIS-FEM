clear
clc
R=100
mesh=16
ndof=6;

RStype=[1 0 0 0 0 0 0
  0 1 0 0 0 0 0
  0 0 1 0 0 0 0
  0 0 0 1 0 0 0];

[nodeID,node,EL,RS]=func_platsq_4n_hemisp(R,mesh,RStype,ndof);
trisurf(EL,node(:,1),node(:,2),node(:,3));
axis equal

function [nodeID,node,EL,RS]=func_platsq_4n_hemisp(R,mesh,RStype,ndof)

%twisted beam generated based on function as follow paper

% function input
% b        : lebar pelat arah x
% L        : panjang pelat arah y
% Nt        : segmentasi mesh arah theta
% Ns        : segmentasi mesh arah s
% RStype    : boundary element ( down-right-up-left)
% ndof        : jumlah degree of freedom

ELnode=4; % element with n-node
sp=1; % split, square=1 triangle=2
Na=mesh; Nb=mesh;

% syms alpha bheta
xt=@(alpha,bheta) [R*cos(alpha)*cos(bheta)]
yt=@(alpha,bheta) [R*sin(alpha)*cos(bheta)]
zt=@(alpha,bheta) [R*sin(bheta)]

[nodeID,temp,~,~]=func_platsq_4n_concmesh_skew(ndof,mesh,1,RStype,0);

alpha=temp(:,1).*pi()/2;
bheta=temp(:,2).*72/180*pi();
% node=[nodemap_x(:) nodemap_y(:) nodemap_z(:)]
scatter(alpha,bheta)

loop=0;
for i=1:(mesh+1)^2
    %         loop=(i-1)*length(bheta)+j;
    loop=loop+1
    node(loop,:)=[xt(alpha(i),bheta(i))...
                   yt(alpha(i),bheta(i))...
                   zt(alpha(i),bheta(i))] 
end

% generate element
EL=zeros(Na*Nb*sp,ELnode); loop=0;
for j=1:Nb
    for i=1:Na
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

% generate restrain
RSmap=zeros((Nb+1),(Na+1),ndof);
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

function [nodeID,node,EL,RS]=func_platsq_3n_hemisp(R,mesh,RStype,ndof)

%twisted beam generated based on function as follow paper

% function input
% b        : lebar pelat arah x
% L        : panjang pelat arah y
% Nt        : segmentasi mesh arah theta
% Ns        : segmentasi mesh arah s
% RStype    : boundary element ( down-right-up-left)
% ndof        : jumlah degree of freedom

ELnode=3; % element with n-node
sp=2; % split, square=1 triangle=2
Na=mesh; Nb=mesh;

% syms alpha bheta
xt=@(alpha,bheta) [R*cos(alpha)*cos(bheta)]
yt=@(alpha,bheta) [R*sin(alpha)*cos(bheta)]
zt=@(alpha,bheta) [R*sin(bheta)]

[nodeID,temp,~,~]=func_platsq_3n_concmesh(ndof,mesh,1,RStype);


alpha=temp(:,1).*pi()/2;
bheta=temp(:,2).*72/180*pi();
loop=0;
for i=1:(mesh+1)^2
    %         loop=(i-1)*length(bheta)+j;
    loop=loop+1
    node(loop,:)=[xt(alpha(i),bheta(i))...
                   yt(alpha(i),bheta(i))...
                   zt(alpha(i),bheta(i))] ;
end

% generate element
EL=zeros(Na*Nb*sp,ELnode); loop=0;
for j=1:Nb
    for i=1:Na
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1)];
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

% generate restrain
RSmap=zeros((Nb+1),(Na+1),ndof);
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