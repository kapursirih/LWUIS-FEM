% %{ 
clear; clc; tic; close all; format short

ndof=6;
R=25;
L=25;
Nt=4;
NL=4;

RStype=[
  0 1 0 1 0 1 %down
  0 0 0 0 0 0   %right
    1 0 1 0 1 0   %up
  1 0 0 0 1 1];   %left


 [nodeID,node,EL,RS,RSmap,norm]=trial(R,L,Nt,NL,RStype,ndof)
 

figure; plot1=trisurf(EL,node(:,1),node(:,2),node(:,3));  view(30,30); axis equal; 
plot1.FaceColor='none';
xlabel('x-axis')
ylabel('y-axis')
zlabel('z-axis')

hold on
quiver3(node(:,1),node(:,2),node(:,3),norm(:,1),norm(:,2),norm(:,3))
quiver3(node(:,1),node(:,2),node(:,3),RS(:,2),RS(:,3)*0,RS(:,4)*0)
quiver3(node(:,1),node(:,2),node(:,3),RS(:,2)*0,RS(:,3),RS(:,4)*0)
quiver3(node(:,1),node(:,2),node(:,3),RS(:,2)*0,RS(:,3)*0,RS(:,4))
hold off

% gap=1/100*L
% text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
% xlim([0 500])
% ylim([0 500])
% xticks(0:100:500)
% yticks(0:100:500)

% n = get(gcf,'Number')
% figname=strcat('scordelis\figure',num2str(n))
% print(figname,'-dpng')

%}

function [nodeID,node,EL,RS,RSmap,norm]=trial(R,L,Nt,NL,RStype,ndof)
%twisted beam generated based on function as follow paper

% function input
% R        : radius of scordelis
% L        : length of scordelis plate
% Nt        : mesh on angle
% NL        : mesh on length
% RStype    : boundary element ( down-right-up-left)
% ndof      : number of degree of freedom

P=1; %theta vector unit
[nodeID,node_rectang,EL_rectang,~,~,~]=func_platsq_4n_distort_incr_var1b(ndof,Nt,NL,P,L,RStype);

%spherical angle coordinate on each node
theta_node=pi()/2-node_rectang(:,1).*40/180*pi();
L_node=node_rectang(:,2);
ELnode=4; % number of node in 1 element
sp=1; % element split, square=1 triangle=2

node=[R*cos(theta_node) L_node R*sin(theta_node)]; % node coordinate [x,y,z]
norm=[cos(theta_node) zeros((Nt+1)*(NL+1),1) sin(theta_node)];

%{
% generate for node matrix
loop=0; 
node=zeros((Nt+1)*(NL+1),3); 
norm=zeros((Nt+1)*(NL+1),3); 
nodeID=zeros(Nt+1,NL+1); %loop preparation
for j=1:NL+1
  for i=1:Nt+1
    loop=loop+1;
    theta_i=theta_node(loop); % get theta value on index-i
    L_i=L_node(loop); % get length value on index-i
    node(loop,:)=[R*cos(theta_i) L_i R*sin(theta_i)]; % node coordinate [x,y,z]
    norm(loop,:)=[cos(theta_i) 0 sin(theta_i)];
    nodeID(i,j)=loop; %node ID mapping, i=theta mesh, j=length mesh
  end
end
%}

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

