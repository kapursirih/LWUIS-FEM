%{
clear
clc
tic
ndof=6
regmesh=64;
R=8
RStype=[
  1 0 0 0 0 0
  0 1 0 0 0 0
  0 0 1 0 0 0];
[IDmap,node,EL,RS,RSmap,norm]=trial(ndof,regmesh,R,RStype);
toc
trisurf(EL,node(:,1),node(:,2),node(:,3))
hold on
quiver3(node(:,1),node(:,2),node(:,3),norm(:,1),norm(:,2),norm(:,3))
hold off
% gap=1/100*R
% text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
test=norm(:,1).^2+norm(:,2).^2+norm(:,3).^2;
%}

function [IDmap,node,EL,RS,RSmap,norm]=trial(ndof,regmesh,R,RStype)

%% anonymous function
xt=@(alpha,bheta,R) [R.*cos(alpha).*cos(bheta)]; %hemispherical x
yt=@(alpha,bheta,R) [R.*sin(alpha).*cos(bheta)]; % hemispherical y
zt=@(alpha,bheta,R) [R.*sin(bheta)]; % hemishperical z
N_tri=@(s,t)[1-s-t s t ]; % shape function for triangle
N_quad=@(s,t) 1/4*[(1-s).*(1-t) (1+s).*(1-t) (1+s).*(1+t) (1-s).*(1+t)]; % shape function for quadrilateral

%% generate tetrahedral shape
p=[1 0 0; 0 1 0; 0 0 1]; %3-point tetrahedral

% % in triangle surface, divide into 3 zone (isoparametic coordinate)
zone(:,:,1)=[0.5 0.5; 0 1; 0 0.5; 1/3 1/3]; % zone1 (top)
zone(:,:,2)=[0 0.5; 0 0; 0.5 0; 1/3 1/3]; % zone2 (left)
zone(:,:,3)=[0.5 0; 1 0;0.5 0.5; 1/3 1/3]; % zone2 (right)

% get corner coordinate on every zone of tetrahedral (3zone of spherical)
pe(:,:,1)=N_tri(zone(:,1,1),zone(:,2,1))*p.';
pe(:,:,2)=N_tri(zone(:,1,2),zone(:,2,2))*p.';
pe(:,:,3)=N_tri(zone(:,1,3),zone(:,2,3))*p.';

%generate tetrahedral mesh  coordinate on each zone
[gs_y,gs_x]=meshgrid(linspace(-1,1,regmesh+1)); %isoparametric mesh point on each zone
pst(:,:,1)=N_quad(gs_x(:),gs_y(:))*pe(:,:,1); %zone1 tetrahedral coordinate
pst(:,:,2)=N_quad(gs_x(:),gs_y(:))*pe(:,:,2); %zone2 tetrahedral coordinate
pst(:,:,3)=N_quad(gs_x(:),gs_y(:))*pe(:,:,3); %zone3 tetrahedral coordinate

%%  generate hemispherical shape
[nodezone(:,1,:),nodezone(:,2,:),~] = cart2sph(pst(:,1,:),pst(:,2,:),pst(:,3,:)); %spherical coordinate from tetrahedral

%reshape node_sherical into format mapping zone[mesh-1, mesh-2, dimension]
nodemap1=reshape(nodezone(:,:,1),regmesh+1,regmesh+1,2);
nodemap2=reshape(nodezone(:,:,2),regmesh+1,regmesh+1,2);
nodemap3=reshape(nodezone(:,:,3),regmesh+1,regmesh+1,2);

IDmap1=reshape([1:(regmesh+1)^2],regmesh+1,regmesh+1); % ID map zone 1
IDmap2=reshape([1:(regmesh+1)*(regmesh)],regmesh,regmesh+1)+IDmap1(regmesh+1,regmesh+1); % ID map zone 2 (without boundary of zone 1)
IDmap3=reshape([1:(regmesh)*(regmesh)],regmesh,regmesh)+IDmap2(regmesh,regmesh+1); % ID map zone 3 (without boundary of zone 1 and zone 2)
IDmap2=[flip(IDmap1(:,end).'); IDmap2]; % add boundary ID map zone 1 into ID map zone 2
IDmap3=[[flip(IDmap2(2:end,end).'); IDmap3] flip(IDmap1(1,:)).']; % add boundary ID map zone 1 & 2 into ID map zone 3
IDmap(:,:,1)=IDmap1; % combine into ID map matrix
IDmap(:,:,2)=IDmap2; % combine into ID map matrix
IDmap(:,:,3)=IDmap3; % combine into ID map matrix

node_temp=[reshape(permute(nodemap1,[3 1 2]),2,[]).'
           reshape(permute(nodemap2,[3 1 2]),2,[]).'
           reshape(permute(nodemap3,[3 1 2]),2,[]).']; % temporary nodelist 
[~,ID,~]=unique(IDmap(:),'rows'); % get unique ID of node list 

node_sph=node_temp(ID,:); % node spherical list

node=[xt(node_sph(:,1),node_sph(:,2),R)...
  yt(node_sph(:,1),node_sph(:,2),R)...
  zt(node_sph(:,1),node_sph(:,2),R)]; % convert node spherical to cartesian


norm=node./sqrt(node(:,1).^2+node(:,2).^2+node(:,3).^2);


%% generate element matrix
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