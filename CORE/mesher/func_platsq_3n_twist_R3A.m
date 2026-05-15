%{
clear; clc; close all;
Nt=12;
Ns=2;
b=1.1;
L=12;
ndof=6;

RStype=[1 0 0 0 0 0 0
  0 1 0 0 0 0 0
  0 0 1 0 0 0 0
  0 0 0 1 0 0 0];

[nodeID,node,EL,RS,norm]=trial(b,L,Nt,Ns,RStype,ndof);
trisurf(EL,node(:,1),node(:,2),node(:,3));
hold on
quiver3(node(:,1),node(:,2),node(:,3),norm(:,1),norm(:,2),norm(:,3))
axis equal
hold off
%}

function [nodeID,node,EL,RS,norm]=func_platsq_3n_twist_R3A(b,L,Nt,Ns,RStype,ndof)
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

theta_list=linspace(0,pi()/2,Nt+1);
s_list=linspace(-0.5*b,0.5*b,Ns+1);

% generate for node
loop=0;
for j=1:Ns+1
  for i=1:Nt+1
    loop=loop+1;
    theta=theta_list(i);
    s=s_list(j);
    node(loop,:)=[s*sin(theta) 2*theta/pi()*L s*cos(theta)];
    norm(loop,:)=[-L/(pi()/2)*cos(theta) s L/(pi()/2)*sin(theta)]/((L/(pi()/2))^2+s^2)^0.5;
    nodeID(i,j)=loop;
  end
end

% generate element
EL=zeros(Nt*Ns*sp,ELnode); loop=0;
for j=1:Ns
  for i=1:Nt
    loop=loop+1;
    EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i,j+1)];
    loop=loop+1;
    EL(loop,:)=[nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
  end
end

% generate restrain
RSmap=zeros((Nt+1),(Ns+1),ndof);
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
