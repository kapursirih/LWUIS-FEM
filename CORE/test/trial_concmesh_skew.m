ndof=6
mesh=2
L=1000
RStype=[
  1 0 0 0 0 0
  0 1 0 0 0 0
  0 0 1 0 0 0
  0 0 0 1 0 0]

theta=0/180*pi()

[nodeID,node,EL,RS,RSmap]=func_platsq_4n_concmesh_skew(ndof,mesh,L,RStype,theta)

trimesh(EL,node(:,1),node(:,2),node(:,3))
axis equal

%% function
function [nodeID,node,EL,RS,RSmap]=func_platsq_4n_concmesh_skew(ndof,mesh,L,RStype,theta)

N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)];
dN=@(s,t) 1/4*[(-1+t) (1-t) (1+t) (-1-t);
    (-1+s) (-1-s) (1+s) (1-s)];
regmesh=0.5*mesh;

[gs_x,gs_y]=meshgrid(linspace(-1,1,regmesh+1));

rt1=1/3;
rt2=1-rt1;

xy(:,:,1)=[0 0
    rt1*L 0
    L/2 L/2
    0 rt1*L];
xy(:,:,2)=[rt1*L 0
    L 0
    L rt2*L
    L/2 L/2];
xy(:,:,3)=[0 rt1*L
    L/2 L/2
    rt2*L L
    0 L];
xy(:,:,4)=[L/2 L/2
    L rt2*L
    L L
    rt2*L L];

g_x=zeros([size(gs_x),4]);
g_y=zeros([size(gs_y),4]);
x=zeros(size(gs_x));
y=zeros(size(gs_y));
for i=1:4
    for j=1:numel(gs_x)
        s=gs_x(j); t=gs_y(j);
        Nst=N(s,t);
        x(j)=Nst*xy(:,1,i);
        y(j)=Nst*xy(:,2,i);
    end
    g_x(:,:,i)=x;
    g_y(:,:,i)=y;
end
gg_x=[ g_x(:,:,1) g_x(:,2:end,2); g_x(2:end,:,3) g_x(2:end,2:end,4);].';
gg_y=[ g_y(:,:,1) g_y(:,2:end,2); g_y(2:end,:,3) g_y(2:end,2:end,4);].';
gg_z=zeros(size(gg_y));
nodeID=reshape(1:numel(gg_x),size(gg_x));

node=[gg_x(:) gg_y(:) gg_z(:)];

% skew transformation
ky=cos(theta); ks=tan(theta);
node= [([1 ks; 0 1]*([1 0; 0 ky]*node(:,1:2).')).' node(:,3)];



EL=zeros((2*regmesh)^2,4);
loop=0;
for j=1:2*regmesh
    for i=1:2*regmesh
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

%% generate restrain
RSmap=zeros([size(gg_x),ndof]);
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
