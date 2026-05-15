clear
clc
regmesh=4
R=1
ndof=6
RStype=[
  1 0 0 0 0 0 %x axis
  0 1 0 0 0 0 % y axis
  0 0 1 0 0 0] % z=0
[IDmap,node,EL,RS]=func_hemispherical_4n(ndof,regmesh,R,RStype);
%plot checker
figure; plot1=trisurf(EL,node(:,1),node(:,2),node(:,3));  view(15,75); axis equal;
gap=1/100*R
% text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
axis equal
xlabel('x'); ylabel('y'); zlabel('z');
% pos_EL=squeeze(mean(reshape(node(EL,:),size(EL,1),size(EL,2),[]),2))
% text(pos_EL(:,1)+gap,pos_EL(:,2)+gap,pos_EL(:,3)+gap,num2str([1:size(pos_EL,1)].'))

function [IDmap,node,EL,RS]=func_hemispherical_3n_v1(ndof,regmesh,R,RStype)
% triangular mesher type-1

xt=@(alpha,bheta,R) [R*cos(alpha)*cos(bheta)]; %hemispherical x
yt=@(alpha,bheta,R) [R*sin(alpha)*cos(bheta)]; % hemispherical y 
zt=@(alpha,bheta,R) [R*sin(bheta)]; % hemishperical z
N_tri=@(s,t)[s t 1-s-t]; % shape function for triangle
N_quad=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % shape function for quadrilateral

p=[1 0 0; 0 1 0; 0 0 1]; %3-point tetrahedral

%generate tetrahedral vector unit on zone1
zone(:,:,1)=[0 0.5; 0 0; 0.5 0; 1/3 1/3];%zone1(atas)
zone(:,:,2)=[0.5 0; 1 0;0.5 0.5; 1/3 1/3];
zone(:,:,3)=[0.5 0.5; 0 1; 0 0.5; 1/3 1/3]

loop=0 %loop for generate alpha bheta (spherical coordinate)
for j=1:size(zone,3)
for i=1:size(zone,1)
    s=zone(i,1,j); t=zone(i,2,j);
    pe(i,:,j)=N_tri(s,t)*p;
end
end

for i=1:size(pe,3)
[alphae(:,i),bhetae(:,i),re(:,i)] = cart2sph(pe(:,1,i),pe(:,2,i),pe(:,3,i));
end

%generate tetrahedral mesh coordinate on zone1
[gs_x,gs_y]=meshgrid(linspace(-1,1,regmesh+1)); %isoparametric mesh point on each zone
loop=0 %loop for generate alpha bheta (spherical coordinate)
for k=1:(size(pe,3)); loop=0;
for i=1:(size(gs_x,1))
  for j=1:(size(gs_y,2)); loop=loop+1;
    s=gs_x(i,j);
    t=gs_y(i,j)    ;
    pst(loop,:,k)=N_quad(s,t)*pe(:,:,k);
  end
end
end

for i=1:size(pst,3)
[alpha(:,i),bheta(:,i),r(:,i)] = cart2sph(pst(:,1,i),pst(:,2,i),pst(:,3,i));
end


%generate hemispherical mesh node
for j=1:size(alpha,2)
loop=0; 
for i=1:size(alpha,1)
    loop=loop+1;
    nodezone(loop,:,j)=[xt(alpha(i,j),bheta(i,j),R)...
                   yt(alpha(i,j),bheta(i,j),R)...
                   zt(alpha(i,j),bheta(i,j),R)];
end
end

nodemap1=reshape(nodezone(:,:,1),regmesh+1,regmesh+1,3);
nodemap2=reshape(nodezone(:,:,2),regmesh+1,regmesh+1,3);
nodemap3=reshape(nodezone(:,:,3),regmesh+1,regmesh+1,3);




IDmap1=reshape([1:(regmesh+1)^2],regmesh+1,regmesh+1);
IDmap2=reshape([1:(regmesh+1)*(regmesh)],regmesh,regmesh+1)+IDmap1(regmesh+1,regmesh+1);
IDmap3=reshape([1:(regmesh)*(regmesh)],regmesh,regmesh)+IDmap2(regmesh,regmesh+1);
IDmap2=[flip(IDmap1(:,end).'); IDmap2];
IDmap3=[[flip(IDmap2(2:end,end).'); IDmap3] flip(IDmap1(1,:)).'];
IDmap(:,:,1)=IDmap1;
IDmap(:,:,2)=IDmap2;
IDmap(:,:,3)=IDmap3;

% node= [reshape(permute(nodemap,[4 1 2 3]),3,[]).']

node=[reshape(permute(nodemap1,[3 1 2]),3,[]).'
  reshape(permute(nodemap2,[3 1 2]),3,[]).'
  reshape(permute(nodemap3,[3 1 2]),3,[]).'];
node=[IDmap(:) node];
node=unique(node,'rows');
node(:,1)=[];

loop=0;
for k=1:3
for j=1:regmesh
    for i=1:regmesh
        loop=loop+1;
        EL(loop,:)=[IDmap(i,j,k) IDmap(i+1,j,k) IDmap(i+1,j+1,k) ];
                loop=loop+1;
        EL(loop,:)=[IDmap(i,j,k)  IDmap(i+1,j+1,k) IDmap(i,j+1,k)];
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





%plot checker
trisurf(EL,node(:,1),node(:,2),node(:,3));
hold on
quiver3(node(:,1),node(:,2),node(:,3),node(:,1)*0,node(:,1)*0,RS(:,4)); % check restrain
hold off
axis equal
xlabel('x'); ylabel('y'); zlabel('z');
end

function [IDmap,node,EL,RS]=func_hemispherical_3n_v2(ndof,regmesh,R,RStype)
% triangular mesher type-1


xt=@(alpha,bheta,R) [R*cos(alpha)*cos(bheta)]; %hemispherical x
yt=@(alpha,bheta,R) [R*sin(alpha)*cos(bheta)]; % hemispherical y 
zt=@(alpha,bheta,R) [R*sin(bheta)]; % hemishperical z
N_tri=@(s,t)[s t 1-s-t]; % shape function for triangle
N_quad=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % shape function for quadrilateral

p=[1 0 0; 0 1 0; 0 0 1]; %3-point tetrahedral

%generate tetrahedral vector unit on zone1
zone(:,:,1)=[0 0.5; 0 0; 0.5 0; 1/3 1/3];%zone1(atas)
zone(:,:,2)=[0.5 0; 1 0;0.5 0.5; 1/3 1/3];
zone(:,:,3)=[0.5 0.5; 0 1; 0 0.5; 1/3 1/3]

loop=0 %loop for generate alpha bheta (spherical coordinate)
for j=1:size(zone,3)
for i=1:size(zone,1)
    s=zone(i,1,j); t=zone(i,2,j);
    pe(i,:,j)=N_tri(s,t)*p;
end
end

for i=1:size(pe,3)
[alphae(:,i),bhetae(:,i),re(:,i)] = cart2sph(pe(:,1,i),pe(:,2,i),pe(:,3,i));
end

%generate tetrahedral mesh coordinate on zone1
[gs_x,gs_y]=meshgrid(linspace(-1,1,regmesh+1)); %isoparametric mesh point on each zone
loop=0 %loop for generate alpha bheta (spherical coordinate)
for k=1:(size(pe,3)); loop=0;
for i=1:(size(gs_x,1))
  for j=1:(size(gs_y,2)); loop=loop+1;
    s=gs_x(i,j);
    t=gs_y(i,j)    ;
    pst(loop,:,k)=N_quad(s,t)*pe(:,:,k);
  end
end
end

for i=1:size(pst,3)
[alpha(:,i),bheta(:,i),r(:,i)] = cart2sph(pst(:,1,i),pst(:,2,i),pst(:,3,i));
end


%generate hemispherical mesh node
for j=1:size(alpha,2)
loop=0; 
for i=1:size(alpha,1)
    loop=loop+1;
    nodezone(loop,:,j)=[xt(alpha(i,j),bheta(i,j),R)...
                   yt(alpha(i,j),bheta(i,j),R)...
                   zt(alpha(i,j),bheta(i,j),R)];
end
end

nodemap1=reshape(nodezone(:,:,1),regmesh+1,regmesh+1,3);
nodemap2=reshape(nodezone(:,:,2),regmesh+1,regmesh+1,3);
nodemap3=reshape(nodezone(:,:,3),regmesh+1,regmesh+1,3);




IDmap1=reshape([1:(regmesh+1)^2],regmesh+1,regmesh+1);
IDmap2=reshape([1:(regmesh+1)*(regmesh)],regmesh,regmesh+1)+IDmap1(regmesh+1,regmesh+1);
IDmap3=reshape([1:(regmesh)*(regmesh)],regmesh,regmesh)+IDmap2(regmesh,regmesh+1);
IDmap2=[flip(IDmap1(:,end).'); IDmap2];
IDmap3=[[flip(IDmap2(2:end,end).'); IDmap3] flip(IDmap1(1,:)).'];
IDmap(:,:,1)=IDmap1;
IDmap(:,:,2)=IDmap2;
IDmap(:,:,3)=IDmap3;

% node= [reshape(permute(nodemap,[4 1 2 3]),3,[]).']

node=[reshape(permute(nodemap1,[3 1 2]),3,[]).'
  reshape(permute(nodemap2,[3 1 2]),3,[]).'
  reshape(permute(nodemap3,[3 1 2]),3,[]).'];
node=[IDmap(:) node];
node=unique(node,'rows');
node(:,1)=[];

loop=0;
for k=1:3
for j=1:regmesh
    for i=1:regmesh
        loop=loop+1;
        EL(loop,:)=[IDmap(i,j,k) IDmap(i+1,j,k) IDmap(i,j+1,k)  ];
                loop=loop+1;
        EL(loop,:)=[IDmap(i+1,j,k) IDmap(i+1,j+1,k) IDmap(i,j+1,k)];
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





%plot checker
trimesh(EL,node(:,1),node(:,2),node(:,3));
hold on
% quiver3(node(:,1),node(:,2),node(:,3),node(:,1)*0,node(:,1)*0,RS(:,2)); % check restrain
hold off
axis equal
xlabel('x'); ylabel('y'); zlabel('z');
end


function [IDmap,node,EL,RS]=func_hemispherical_4n(ndof,regmesh,R,RStype)


xt=@(alpha,bheta,R) [R*cos(alpha)*cos(bheta)]; %hemispherical x
yt=@(alpha,bheta,R) [R*sin(alpha)*cos(bheta)]; % hemispherical y 
zt=@(alpha,bheta,R) [R*sin(bheta)]; % hemishperical z
N_tri=@(s,t)[s t 1-s-t]; % shape function for triangle
N_quad=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % shape function for quadrilateral

p=[1 0 0; 0 1 0; 0 0 1]; %3-point tetrahedral

%generate tetrahedral vector unit on zone1
zone(:,:,1)=[0 0.5; 0 0; 0.5 0; 1/3 1/3];%zone1(atas)
zone(:,:,2)=[0.5 0; 1 0;0.5 0.5; 1/3 1/3];
zone(:,:,3)=[0.5 0.5; 0 1; 0 0.5; 1/3 1/3]

loop=0 %loop for generate alpha bheta (spherical coordinate)
for j=1:size(zone,3)
for i=1:size(zone,1)
    s=zone(i,1,j); t=zone(i,2,j);
    pe(i,:,j)=N_tri(s,t)*p;
end
end

for i=1:size(pe,3)
[alphae(:,i),bhetae(:,i),re(:,i)] = cart2sph(pe(:,1,i),pe(:,2,i),pe(:,3,i));
end

%generate tetrahedral mesh coordinate on zone1
[gs_x,gs_y]=meshgrid(linspace(-1,1,regmesh+1)); %isoparametric mesh point on each zone
loop=0 %loop for generate alpha bheta (spherical coordinate)
for k=1:(size(pe,3)); loop=0;
for i=1:(size(gs_x,1))
  for j=1:(size(gs_y,2)); loop=loop+1;
    s=gs_x(i,j);
    t=gs_y(i,j)    ;
    pst(loop,:,k)=N_quad(s,t)*pe(:,:,k);
  end
end
end

for i=1:size(pst,3)
[alpha(:,i),bheta(:,i),r(:,i)] = cart2sph(pst(:,1,i),pst(:,2,i),pst(:,3,i));
end


%generate hemispherical mesh node
for j=1:size(alpha,2)
loop=0; 
for i=1:size(alpha,1)
    loop=loop+1;
    nodezone(loop,:,j)=[xt(alpha(i,j),bheta(i,j),R)...
                   yt(alpha(i,j),bheta(i,j),R)...
                   zt(alpha(i,j),bheta(i,j),R)];
end
end

nodemap1=reshape(nodezone(:,:,1),regmesh+1,regmesh+1,3);
nodemap2=reshape(nodezone(:,:,2),regmesh+1,regmesh+1,3);
nodemap3=reshape(nodezone(:,:,3),regmesh+1,regmesh+1,3);




IDmap1=reshape([1:(regmesh+1)^2],regmesh+1,regmesh+1);
IDmap2=reshape([1:(regmesh+1)*(regmesh)],regmesh,regmesh+1)+IDmap1(regmesh+1,regmesh+1);
IDmap3=reshape([1:(regmesh)*(regmesh)],regmesh,regmesh)+IDmap2(regmesh,regmesh+1);
IDmap2=[flip(IDmap1(:,end).'); IDmap2];
IDmap3=[[flip(IDmap2(2:end,end).'); IDmap3] flip(IDmap1(1,:)).'];
IDmap(:,:,1)=IDmap1;
IDmap(:,:,2)=IDmap2;
IDmap(:,:,3)=IDmap3;

% node= [reshape(permute(nodemap,[4 1 2 3]),3,[]).']

node=[reshape(permute(nodemap1,[3 1 2]),3,[]).'
  reshape(permute(nodemap2,[3 1 2]),3,[]).'
  reshape(permute(nodemap3,[3 1 2]),3,[]).'];
node=[IDmap(:) node];
node=unique(node,'rows');
node(:,1)=[];

loop=0;
for k=1:3
for j=1:regmesh
    for i=1:regmesh
        loop=loop+1;
        EL(loop,:)=[IDmap(i,j,k) IDmap(i+1,j,k) IDmap(i+1,j+1,k) IDmap(i,j+1,k) ];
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
end
