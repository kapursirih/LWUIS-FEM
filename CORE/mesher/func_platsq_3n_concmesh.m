%% function
function [nodeID,node,EL,RS]=func_platsq_3n_concmesh(ndof,mesh,L,RStype)

N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)];
dN=@(s,t) 1/4*[(-1+t) (1-t) (1+t) (-1-t);
    (-1+s) (-1-s) (1+s) (1-s)];
regmesh=0.5*mesh;

[gs_x,gs_y]=meshgrid(linspace(-1,1,regmesh+1));

xy(:,:,1)=2*[0 0
    L/6 0
    L/4 L/4
    0 L/6];
xy(:,:,2)=2*[L/6 0
    L/2 0
    L/2 L/3
    L/4 L/4];
xy(:,:,3)=2*[0 L/6
    L/4 L/4
    L/3 L/2
    0 L/2];
xy(:,:,4)=2*[L/4 L/4
    L/2 L/3
    L/2 L/2
    L/3 L/2];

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

EL=zeros((2*2*regmesh)^2,3);
loop=0;
for j=1:2*regmesh
    for i=1:2*regmesh
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1)];
                loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j+1) nodeID(i,j+1)];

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
