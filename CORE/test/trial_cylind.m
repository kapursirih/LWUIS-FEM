clear
clc

Nt=8;
Ns=8;
b=3;
L=6;
ndof=6;

RStype=[
    1 0 0 0 0 0
  0 1 0 0 0 0
  0 0 1 0 0 0
  0 0 0 1 0 0];

[nodeID,node,EL,RS]=func_platsq_4n_cylind(b,L,Nt,Ns,RStype,ndof);
trisurf(EL,node(:,1),node(:,2),node(:,3));
gap=1/100*b
text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
axis equal



function [nodeID,node,EL,RS]=func_platsq_3n_cylind(R,L,Nt,NL,RStype,ndof)
%twisted beam generated based on function as follow paper

% function input
% b        : lebar pelat arah x
% L        : panjang pelat arah y
% Nt        : segmentasi mesh arah theta
% Ns        : segmentasi mesh arah s
% RStype    : boundary element ( down-right-up-left)
% ndof        : jumlah degree of freedom

%% input inside function
ELnode=3; % element with n-node
sp=2; % split, square=1 triangle=2

theta_list=linspace(0,pi()/2,Nt+1);
L_list=linspace(0,L,NL+1);

% generate for node
loop=0;
for i=1:Nt+1
  for j=1:NL+1
    loop=loop+1;
  theta=theta_list(i);
  L=L_list(j);
  node(loop,:)=[R*cos(theta) L R*sin(theta)];
  nodeID(i,j)=loop;
  end
end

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

end
