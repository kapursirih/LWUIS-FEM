%{
clear
clc
tic
ndof=6
Nt=4;
NL=8;
R=20;
L=100
RStype=[
  1 0 0 0 0 0
  0 1 0 0 0 0
  0 1 0 0 0 0
  0 0 1 0 0 0];

[nodeID,node,EL,RS,RSmap,norm]=trial(R,L,Nt,NL,RStype,ndof)
toc
trisurf(EL,node(:,1),node(:,2),node(:,3))
hold on
% quiver3(node(:,1),node(:,2),node(:,3),norm(:,1),norm(:,2),norm(:,3))
quiver3(node(:,1),node(:,2),node(:,3),RS(:,2),RS(:,3)*0,RS(:,4)*0)
quiver3(node(:,1),node(:,2),node(:,3),RS(:,2)*0,RS(:,3),RS(:,4)*0)
quiver3(node(:,1),node(:,2),node(:,3),RS(:,2)*0,RS(:,3)*0,RS(:,4))
hold off
gap=1/100*R
text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
test=norm(:,1).^2+norm(:,2).^2+norm(:,3).^2;
%}
function [nodeID,node,EL,RS,RSmap,norm]=func_shell_cylind_4n_regular_NRL(R,L,Nt,NL,RStype,ndof)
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

theta_list=linspace(pi()/2,0,Nt+1);
L_list=linspace(0,L,NL+1);
node=zeros((NL+1)*(Nt+1),3);
norm=zeros((NL+1)*(Nt+1),3);
nodeID=zeros(Nt+1,NL+1);
% generate for node
loop=0;
for j=1:NL+1
  for i=1:Nt+1
    loop=loop+1;
    theta=theta_list(i);
    L=L_list(j);
    node(loop,:)=[R*cos(theta) L R*sin(theta)];
    norm(loop,:)=[cos(theta) 0 sin(theta)];
    nodeID(i,j)=loop;
  end
end



% generate element
EL=zeros(Nt*NL*sp,ELnode); loop=0;
for j=1:NL
    for i=1:Nt
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

% generate restrain
RSmap=zeros((Nt+1),(NL+1),ndof);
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
