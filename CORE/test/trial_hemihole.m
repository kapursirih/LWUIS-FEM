%{ 
clear
clc
R=100
mesh=80
ndof=6;

RStype=[1 0 0 0 0 0 0 % Z=0 (x-y plane)
  0 1 0 0 0 0 0 % side of X=0 (y-z plane)
  0 0 1 0 0 0 0 % side of Z=Zmax
  0 0 0 1 0 0 0]; % side of Y=0  (x-z plane)

[nodeID,node,EL,RS]=func_hemisp_hole_4n(R,mesh,RStype,ndof);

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
function [nodeID,node,EL,RS]=func_hemisp_hole_4n(R,mesh,RStype,ndof)

% function input
% R : radius
% mesh :
% RStype    : boundary element ( down-right-up-left)
% ndof        : jumlah degree of freedom

ELnode=4; % element's node (square=4, triangle=3)
sp=1; % split: (square=1 triangle=2)
Na=mesh; Nb=mesh;

% hemisphere function
xt=@(alpha,bheta) [R*cos(alpha)*cos(bheta)];
yt=@(alpha,bheta) [R*sin(alpha)*cos(bheta)];
zt=@(alpha,bheta) [R*sin(bheta)];

%spherical angle coordinate on each node
alpha=linspace(0,pi()/2,mesh+1); % angle of alpha from 0 to pi/2
bheta=linspace(0,72/180*pi(),mesh+1); % angle of bheta from 0 to 72/180*pi

% cartesian coordinate on each node
loop=0;

for j=1:length(bheta)
  for i=1:length(alpha)
    %         loop=(i-1)*length(bheta)+j;
    loop=loop+1
    node(loop,:)=[xt(alpha(i),bheta(j))...
      yt(alpha(i),bheta(j))...
      zt(alpha(i),bheta(j))];
    nodeID(i,j)=loop; % ID of the node
  end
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

