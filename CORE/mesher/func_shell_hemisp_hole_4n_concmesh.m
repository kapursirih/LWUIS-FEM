%{
clear
clc
R=100
mesh=32
ndof=6;

RStype=[1 0 0 0 0 0 0 % Z=0 (x-y plane)
  0 1 0 0 0 0 0 % side of X=0 (y-z plane)
  0 0 1 0 0 0 0 % side of Z=Zmax
  0 0 0 1 0 0 0]; % side of Y=0  (x-z plane)

[nodeID,node,EL,RS]=trial_func(R,mesh,RStype,ndof);

figure; plot1=trisurf(EL,node(:,1),node(:,2),node(:,3));  view(120,20);  axis equal;
plot1.FaceColor='interp';
xlabel('x');ylabel('y');zlabel('z');

% gap=1/100*R
% text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
%
% hold on
% quiver3(node(:,1),node(:,2),node(:,3),RS(:,2),RS(:,3)*0,RS(:,4)*0)
% quiver3(node(:,1),node(:,2),node(:,3),RS(:,2)*0,RS(:,3),RS(:,4)*0)
% quiver3(node(:,1),node(:,2),node(:,3),RS(:,2)*0,RS(:,3)*0,RS(:,4))
% hold off

n = get(gcf,'Number')
figname=strcat('figure',num2str(n))
print(figname,'-dpng')
%}
function [nodeID,node,EL,RS]=func_shell_hemisp_hole_4n_concmesh(R,mesh,RStype,ndof)
% Hemispherical shell with cut-out problem
%
% function input
% R : radius
% mesh :
% RStype    : boundary element ( down-right-up-left)
% ndof        : jumlah degree of freedom

ELnode=4; % element's node (square=4, triangle=3)
sp=1; % split: (square=1 triangle=2)
mesh_a=mesh; 
mesh_b=mesh;

% hemisphere function
xt=@(alpha,bheta) R*cos(alpha)*cos(bheta);
yt=@(alpha,bheta) R*sin(alpha)*cos(bheta);
zt=@(alpha,bheta) R*sin(bheta);

L=1; % unit length of distort plate
[nodeID,node_rectang,~,~]=func_platsq_4n_concmesh_skew(ndof,mesh,L,RStype,0); % generate node of distort plate with side length=1

%spherical angle coordinate on each node
alpha=node_rectang(:,1).*pi()/2;
bheta=node_rectang(:,2).*72/180*pi();


% cartesian coordinate on each node
node=zeros((mesh_a+1)*(mesh_b+1),3);
for i=1:size(node_rectang,1)
  node(i,:)=[xt(alpha(i),bheta(i))...
    yt(alpha(i),bheta(i))...
    zt(alpha(i),bheta(i))];
end


% generate element
EL=zeros(mesh_a*mesh_b*sp,ELnode); loop=0;
for j=1:mesh_b
  for i=1:mesh_a
    loop=loop+1;
    EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
  end
end

% generate restrain
RSmap=zeros((mesh_a+1),(mesh_b+1),ndof);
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

