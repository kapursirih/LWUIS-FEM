%{
clear
clc
tic
ndof=6
mesh=2;
R=8
RStype=[
  1 0 0 0 0 0
  0 1 0 0 0 0
  0 0 1 0 0 0];
for i=1:100
[IDmap,node,EL,RS,RSmap]=trial(ndof,mesh,R,RStype);
end
toc
trisurf(EL,node(:,1),node(:,2),node(:,3))

% gap=1/100*R
% text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
%}

function [IDmap,node,EL,RS,RSmap]=trial(ndof,mesh,R,RStype)

% function
xyz=@(alpha,bheta,R) [R.*cos(alpha).*cos(bheta) R.*sin(alpha).*cos(bheta) R.*sin(bheta)];
n=@(alpha,bheta) [cos(alpha).*cos(bheta) sin(alpha).*cos(bheta) sin(bheta)];
N_tri=@(s,t)[s t 1-s-t]; % shape function for triangle
N_quad=@(s,t) 1/4.*[(1-s).*(1-t) (1+s).*(1-t) (1+s).*(1+t) (1-s).*(1+t)]; % shape function for quadrilateral
p=[1 0 0; 0 1 0; 0 0 1]; %3-point tetrahedral

regmesh=mesh/2;

% % in tetrahedron surface, break the unit surface into 3 zone (isoparametic coordinate)
zone(:,:,1)=[0 0.5; 0 0; 0.5 0; 1/3 1/3]; % zone1 (top)
zone(:,:,2)=[0.5 0; 1 0;0.5 0.5; 1/3 1/3]; % zone2 (left)
zone(:,:,3)=[0.5 0.5; 0 1; 0 0.5; 1/3 1/3]; % zone3 (right)

% get edge node on each surface part
pe=zeros(4,3,3);
for j=1:size(zone,3) % loop on zone (3 loops)
    s=zone(:,1,j); t=zone(:,2,j); % get triangle coordinate on each zone
    pe(:,:,j)=N_tri(s,t)*p; % get tetrahedral corner coordinate on each zone 
end

% isoparametric coordinate on each zone
[gs_y,gs_x]=meshgrid(linspace(-1,1,regmesh+1)); %isoparametric mesh point on each zone

% the nodes on each part of tetrahedron surface
pst=zeros((regmesh+1)^2,3,3);
for k=1:(size(pe,3))
      s=gs_x(:);
      t=gs_y(:)    ;
      pst(:,:,k)=N_quad(s,t)*pe(:,:,k);
end

% get the spherical coordinate from tetrahedron surface
  [alpha,bheta,r] = cart2sph(pst(:,1,:),pst(:,2,:),pst(:,3,:));
radius=R*ones(size(r)); %prepare the uniform radius

%generate hemispherical mesh node
nodezone=zeros((regmesh+1)^2,3,3);
for k=1:size(alpha,3)
    nodezone(:,:,k)=xyz(alpha(:,1,k),bheta(:,1,k),radius(:,1,k)); % node on each part of hemispheric shell
end

nodemap1=reshape(nodezone(:,:,1),regmesh+1,regmesh+1,3); % node coordinate map on part-1 of hemispherical shell
nodemap2=reshape(nodezone(:,:,2),regmesh+1,regmesh+1,3); % node coordinate map on part-2 of hemispherical shell
nodemap3=reshape(nodezone(:,:,3),regmesh+1,regmesh+1,3); % node coordinate map on part-3 of hemispherical shell

IDmap1=reshape([1:(regmesh+1)^2],regmesh+1,regmesh+1); % ID map on part-1
IDmap2=reshape([1:(regmesh+1)*(regmesh)],regmesh,regmesh+1)+IDmap1(regmesh+1,regmesh+1); % ID map on part-2
IDmap3=reshape([1:(regmesh)*(regmesh)],regmesh,regmesh)+IDmap2(regmesh,regmesh+1); % ID map on part-3
IDmap2=[flip(IDmap1(:,end).'); IDmap2]; % add node border of ID map-1 into ID map-2
IDmap3=[[flip(IDmap2(2:end,end).'); IDmap3] flip(IDmap1(1,:)).']; % add node border of ID map-1 and ID map-2 into ID map-3
IDmap(:,:,1)=IDmap1;
IDmap(:,:,2)=IDmap2;
IDmap(:,:,3)=IDmap3;


node_=[reshape(permute(nodemap1,[3 1 2]),3,[]).'
  reshape(permute(nodemap2,[3 1 2]),3,[]).'
  reshape(permute(nodemap3,[3 1 2]),3,[]).']; % rehape merge node into 3 column (X,Y,Z))
[~,ID,~]=unique(IDmap(:),'rows'); % get unique ID map 

node=node_(ID,:); % get a unique ID only 

% loop for generate element
EL=zeros(regmesh^2*3,4);
loop=0;
for k=1:3
  for j=1:regmesh
    for i=1:regmesh
      loop=loop+1;
      EL(loop,:)=[IDmap(i,j,k) IDmap(i+1,j,k) IDmap(i+1,j+1,k) IDmap(i,j+1,k)  ];
    end
  end
end


%% generate restrain
RSmap=zeros(regmesh+1,regmesh+1,3,ndof);
for i=1:ndof
  if RStype(1,i)==1 % restrain on x axis
    RSmap(end,:,1,i)=RStype(1,i);
    RSmap(:,1,2,i)=RStype(1,i);
  end
  if RStype(2,i)==1 % restrain on y axis
    RSmap(end,:,3,i)=RStype(2,i);
    RSmap(:,1,1,i)=RStype(2,i);
    
  end
  if RStype(3,i)==1 % restrain on z=0
    RSmap(end,:,2,i)=RStype(3,i);
    RSmap(:,1,3,i)=RStype(3,i);
  end
end
% RS=[nodeID(:) reshape(RSmap,[],ndof)];

RS= [IDmap(:) reshape(permute(RSmap,[4 1 2 3]),ndof,[]).'];
RS=unique(RS,'rows');




%{
%plot checker
trimesh(EL,node(:,1),node(:,2),node(:,3));
view(15,75);
axis equal;
xlabel('x')
ylabel('y')
zlabel('z')
gap=1/100*R
text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
%}

end