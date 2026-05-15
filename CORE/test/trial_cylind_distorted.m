clear
clc

Nt=16;
Ns=16;
b=3;
L=3;
ndof=6;

RStype=[
  1 0 0 0 0 0 %side 1 (angle from z axis to x axis on y=0)
  0 1 0 0 0 0 %side 2 (y axis on x=R)
  0 0 1 0 0 0 %side 3 (angle from z axis to x axis on y=L)
  0 0 0 1 0 0]; %side 4 (y axis on x=0)


[nodeID,node,EL,RS]=func_platsq_4n_cylind_distorted(b,L,Nt,Ns,RStype,ndof);
trisurf(EL,node(:,1),node(:,2),node(:,3));
axis equal
xlabel('x')
ylabel('y')
zlabel('z')



function [nodeID,node,EL,RS]=func_platsq_4n_cylind_distorted(R,L,Nt,NL,RStype,ndof)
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

% nodeID=reshape(1:(Nt+1)*(NL+1),(Nt+1),(NL+1)); % mapping sawah
% [nodex,nodey]=meshgrid(linspace(0,L,NL+1),linspace(0,pi()/2,Nt+1));

[nodeID,node,~,~]=func_platsq_4n_concmesh_skew(ndof,NL,L,RStype,0)
% [nodeID,node,~,~]=func_platsq_4n(L,L,NL,NL,RStype,ndof,0)

theta_map=node(:,1)./L*pi()/2;
L_map=node(:,2);

nodemap_x=R*sin(theta_map)
nodemap_y=L_map
nodemap_z=R*cos(theta_map)
node=[nodemap_x(:) nodemap_y(:) nodemap_z(:)]

% scatter3(nodemap_x,nodemap_y,nodemap_z)
% axis equal

% % generate for node
% loop=0;
% for i=1:Nt+1
%   for j=1:NL+1
%     loop=loop+1;
%   theta=theta_list(i);
%   L=L_list(j);
%   node(loop,:)=[R*cos(theta) L R*sin(theta)];
%   nodeID(i,j)=loop;
%   end
% end

% generate element
EL=zeros(Nt*NL*sp,ELnode); loop=0;
for j=1:NL
    for i=1:Nt
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

% generate restrain
RSmap=zeros((NL+1),(Nt+1),ndof);
for i=1:ndof 
    if RStype(1,i)==1
        RSmap(:,1,i)=RStype(1,i); % side 1
    end
    if RStype(2,i)==1
        RSmap(end,:,i)=RStype(2,i); % side 2
    end
    if RStype(3,i)==1
        RSmap(:,end,i)=RStype(3,i); % side 3
    end
    if RStype(4,i)==1
        RSmap(1,:,i)=RStype(4,i); % side 4
    end
end   
RS=[nodeID(:) reshape(RSmap,[],ndof)];

%plot checker
trisurf(EL,node(:,1),node(:,2),node(:,3));
hold on
quiver3(node(:,1),node(:,2),node(:,3),node(:,1)*0,node(:,1)*0,RS(:,3)) % check restrain side2
hold off
axis equal
xlabel('x'); ylabel('y'); zlabel('z');

end


function [nodeID,node,EL,RS]=func_platsq_3n_cylind_distorted(R,L,Nt,NL,RStype,ndof)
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

% nodeID=reshape(1:(Nt+1)*(NL+1),(Nt+1),(NL+1)); % mapping sawah
% [nodex,nodey]=meshgrid(linspace(0,L,NL+1),linspace(0,pi()/2,Nt+1));

% [nodeID,node,~,~]=func_platsq_4n_concmesh(ndof,NL,L,RStype)
[nodeID,node,EL,RS]=func_platsq_4n(L,L,NL,NL,RStype,ndof,0)

theta_map=node(:,1)./L*pi()/2;
L_map=node(:,2);

nodemap_x=R*sin(theta_map)
nodemap_y=L_map
nodemap_z=R*cos(theta_map)
node=[nodemap_x(:) nodemap_y(:) nodemap_z(:)]

% scatter3(nodemap_x,nodemap_y,nodemap_z)
% axis equal

% % generate for node
% loop=0;
% for i=1:Nt+1
%   for j=1:NL+1
%     loop=loop+1;
%   theta=theta_list(i);
%   L=L_list(j);
%   node(loop,:)=[R*cos(theta) L R*sin(theta)];
%   nodeID(i,j)=loop;
%   end
% end

% generate element
EL=zeros(Nt*NL*sp,ELnode); loop=0;
for j=1:NL
    for i=1:Nt
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1)];
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j+1) nodeID(i,j+1)];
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


%plot checker
trisurf(EL,node(:,1),node(:,2),node(:,3));
hold on
quiver3(node(:,1),node(:,2),node(:,3),node(:,1)*0,node(:,1)*0,RS(:,3)) % check restrain side2
hold off
axis equal
xlabel('x'); ylabel('y'); zlabel('z');

end
