% %{
clear; clc;
R=8
ELnode=4
sp=1
un=3
RStype=[1 1 0 %down
  0 1 1 %left
  1 0 1] %right side
mesh=4
[node,EL,RS,ELnode,sp]=trial(R,mesh,RStype,un)
plot3d=trimesh(EL,node(:,1),node(:,2),node(:,1)*0) % plot result
gap=1/100*R
text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))

%}


function [node,EL,RS,ELnode,sp]=trial(R,mesh_r,RStype,un)

% NOTES
%--------------------------------------------------------------------------
% input function
% R : radius circle
% Nmesh : jumlah mesh
% RStype : input boundary sesuai jumlah dof
%--------------------------------------------------------------------------
% input inside function
% m : segmentasi ke arah R inner dan outer
% n : segmentasi ke arah theta
% ELnode : jumlah node dalam 1 element
% sp : jumlah multiplier split dalam genrator 1 element (untuk triangle dst)
% un : jumlah dof dalam 1 element
%--------------------------------------------------------------------------

%{
clear; clc;
m=4 % segmentasi ke arah R
R=8
ELnode=4
sp=1
un=3
RStype=[1 1 0 %down
        0 1 1 %left
        1 0 1] %right side
    Nmesh=8
%}

% shape function
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)];

ELnode=4; % (quadrilateral=4, triangle=3)
sp=1; % split (quadrilateral=1, triangle=2)
mesh_tht=mesh_r; % mesh on angular zone



%% outer part
% mapping for R, theta, and weight of circle/quadrilateral

w_map=repmat(linspace(1,0,mesh_r+1),mesh_tht+1,1); % weight for shape of circle/quadrilateral

R_map=repmat(linspace(1,0.5,mesh_r+1),mesh_tht+1,1)*R; %coordinate R
theta1_map=repmat(linspace(0,0.5,mesh_tht+1).',1,mesh_r+1)*pi/2 ;% coordinate theta
theta2_map=repmat(linspace(0.5,1,mesh_tht+1).',1,mesh_r+1)*pi/2 ;% coordinate theta

xR1=R_map.*cos(theta1_map);
yR1=R_map.*sin(theta1_map);

% coordinate of outer part (if shape is quadrilateral, mesh on radius and theta)
xH_1=R_map.*cos(theta1_map)./(sin(theta1_map)*(sqrt(2)-1)+cos(theta1_map)); % right bottom zone of outer part
yH_1=R_map.*sin(theta1_map)./(sin(theta1_map)*(sqrt(2)-1)+cos(theta1_map));

% combine 2 type coordinate of outer part
x1=xH_1.*(1-w_map)+xR1.*w_map; % weight composition of 2 type shape (quadrilateral and circle) weight based on radius
y1=yH_1.*(1-w_map)+yR1.*w_map;

xR2=R_map.*cos(theta2_map);
yR2=R_map.*sin(theta2_map);

xH_2=R_map.*cos(theta2_map)./(cos(theta2_map)*(sqrt(2)-1)+sin(theta2_map)); % left upper zoneo of outer part
yH_2=R_map.*sin(theta2_map)./(cos(theta2_map)*(sqrt(2)-1)+sin(theta2_map));

% combine 2 type coordinate of outer part
x2=xH_2.*(1-w_map)+xR2.*w_map; % weight composition of 2 type shape (quadrilateral and circle) weight based on radius
y2=yH_2.*(1-w_map)+yR2.*w_map;

ID1=reshape(1:(mesh_r+1)*(mesh_tht+1),mesh_tht+1,mesh_r+1)
node(ID1(:),:)=[x1(:),y1(:)]; % node for outer circle part

add=ID1(end)
ID2=[ID1(end,:); reshape([1:(mesh_r+1)*(mesh_tht)]+add,mesh_tht,mesh_r+1)];
node(ID2(:),:)=[x2(:),y2(:)]; % node for outer circle part

% %{
surf(x1,y1,x1*0);
hold on
surf(x2,y2,x2*0);
hold off
gap=1/100*R
text(node(:,1)+gap,node(:,2)+gap,node(:,1)*0+gap,num2str([1:size(node,1)].'))
%}

% element for outer circle part
k=1:mesh_r*mesh_tht; k=flip(reshape(k,mesh_tht,mesh_r),1);
EL_outer=zeros(mesh_r*mesh_tht,ELnode);
for j=mesh_r:-1:1
  for i=1:mesh_tht
    ID=k(i,j);
    EL_outer(ID,:)=[ID_out(i,j) ID_out(i,j+1) ID_out(i+1,j+1) ID_out(i+1,j)];
  end
end

%% inner circle part
% koordinat relatif (d) pada sisi boundary quadrilateral
d=zeros(mesh_r+1,1);
for i=1:mesh_r+1
  alfa=pi/4/mesh_r*(i-1); % angle of center circle
  beta=3/8*pi; % angle of B point (right bottom of quadrilateral shape)
  gamma=pi-alfa-beta; % angle of top triangle (triangle point : A=center circle, B=right bottom of quadrilateral, C=node-i)
  d(i)=R/2*sin(alfa)/sin(gamma); % length of triangle side from right bottom point to top triangle point (B-C side)
end
gs=2*(d/d(end)-1/2); % convert distance d to isoparametric distance


xn=[0,R/2,R/2*cos(pi/4),0]; % corner point pada quadrilateral
yn=[0,0,R/2*sin(pi/4),R/2]; % corner point pada quadrilateral

% node map (by linear shape function with isoparametric coordinate)
nodex=zeros(mesh_r+1); nodey=zeros(mesh_r+1);
for j=1:mesh_r+1
  for i=1:mesh_r+1
    s=gs(i); t=gs(j);
    Nst=N(s,t);
    nodex(i,j)=Nst*xn.';
    nodey(i,j)=Nst*yn.';
  end
end

% node numbering for inner part
ID_in=zeros(mesh_r+1); loop=0;
for i=mesh_r+1:-1:1
  for j=1:i-1
    % side BC
    loop=loop+1;
    ID_in(i,j)=loop;
  end
  % point C
  loop=loop+1;
  ID_in(i,i)=loop;
  
  for j=i-1:-1:1
    % side CD
    loop=loop+1;
    ID_in(j,i)=loop;
  end
end
node_inner(ID_in(:),:)=[nodex(:),nodey(:)];

% element numbering for inner part
k=1:mesh_r*mesh_r;
k=reshape(k,mesh_r,mesh_r);
EL_inner=zeros(mesh_r*mesh_r,ELnode);
for j=1:mesh_r
  for i=1:mesh_r
    ID=k(i,j);
    EL_inner(ID,:)=[ID_in(i,j) ID_in(i+1,j) ID_in(i+1,j+1) ID_in(i,j+1)];
  end
end

% remove overlapping node between inner part and outer part
node_outer((end-mesh_tht):end,:)=[];
EL_inner=EL_inner+size(node_outer,1);

%% combine node and element on the inner and outer part
node=[node_outer;node_inner];
EL=[EL_outer;EL_inner];

node=[node zeros(size(node,1),1)];

%% restrain support
RS=zeros(size(node,1),un); % preallocation boundary matrix
RSnx=node(:,1)==0; % boundary node on x line
RSny=node(:,2)==0; % boundary node on y line
RSnr=(1:mesh_tht+1).'; % boundary node on circle line

% assign boundary type on matrix boundary
for i=1:un
  if RStype(1,i)==1
    RS(RSnx,i)=RStype(1,i); % boundary on x-axis
  end
  if RStype(2,i)==1
    RS(RSny,i)=RStype(2,i); % boundary on y-axis
  end
  if RStype(3,i)==1
    RS(RSnr,i)=RStype(3,i); % boundary on radius
  end
end

%% Plot
%{
for i=1:size(EL,1)
    for j=1:size(EL,2)-1
        xl=[node(EL(i,j),1) node(EL(i,j+1),1)];
        yl=[node(EL(i,j),2) node(EL(i,j+1),2)];
        plot(xl,yl);
        hold on
    end
    xl=[node(EL(i,j+1),1) node(EL(i,1),1)];
    yl=[node(EL(i,j+1),2) node(EL(i,1),2)];
    plot(xl,yl);
end
hold off
trisurf(EL,node(:,1),node(:,2),node(:,2)*0)
%}

end

