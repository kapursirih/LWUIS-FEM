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
    Nmesh=2
[node,EL,RS,ELnode,sp]=trial(R,Nmesh,RStype,un)
plot3d=trimesh(EL,node(:,1),node(:,2),node(:,1)*0) % plot result
gap=1/100*R
text(node(:,1)+gap,node(:,2)+gap,node(:,2)*0+gap,num2str([1:size(node,1)].'))

%}

function [node,EL,RS,ELnode,sp]=func_platcr_4n_2(R,Nmesh,RStype,un)

% function [node,EL,RS,ELnode,sp]=func_platcr_4n(R,Nmesh,RStype,un)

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

%% input inside function
m=Nmesh;
n=m*2;
ELnode=4;
sp=1;


%% outer circle
R_map=repmat(linspace(1,0.5,m+1),n+1,1)*R; %coordinate R
weight=repmat(linspace(0,1,m+1),n+1,1); % bobot untuk circle/quadrilateral
theta_map=repmat(linspace(0,1,n+1).',1,m+1)*pi/2 ;% coordinate theta

%coordinate type quadrilateral
x1=(theta_map<pi/2).*(theta_map>pi/4).*R_map.*cos(theta_map)./(cos(theta_map)*(sqrt(2)-1)+sin(theta_map))+...
    (theta_map<=pi/4).*R_map.*cos(theta_map)./(sin(theta_map)*(sqrt(2)-1)+cos(theta_map));
y1=(theta_map>pi/4).*R_map.*sin(theta_map)./(cos(theta_map)*(sqrt(2)-1)+sin(theta_map))+...
    (theta_map<=pi/4).*R_map.*sin(theta_map)./(sin(theta_map)*(sqrt(2)-1)+cos(theta_map));

% coordinate type circle
x2=(theta_map<pi/2).*R_map.*cos(theta_map);
y2=R_map.*sin(theta_map);

% combine 2 type coordinate
x=x1.*(weight)+x2.*(1-weight);
y=y1.*(weight)+y2.*(1-weight);

nodeID1=reshape(1:(m+1)*(n+1),(n+1),(m+1)); % ID node for outer circle part
node1(nodeID1(:),:)=[x(:),y(:)]; % node for outer circle part

% element for outer circle part
k=0;
EL1=zeros(m*(n),ELnode);
for j=1:m
    for i=1:n
        k=k+1;
        EL1(k,:)=[nodeID1(i,j) nodeID1(i+1,j) nodeID1(i+1,j+1) nodeID1(i,j+1)];
    end
end

%% inner circle part

% koordinat relatif (d) pada sisi boundary quadrilateral
d=zeros(m+1,1);
for i=1:m+1
    alfa=pi/4/m*(i-1);
    beta=3/8*pi;
    gamma=pi-alfa-beta;
    d(i)=R/2*sin(alfa)/sin(gamma);
    
end
gs=(d/d(m+1)-0.5)/0.5; % koordinat d yang dikonversi menjadi titik gauss

% corner point pada quadrilateral
xn=[0,R/2,R/2*cos(pi/4),0];
yn=[0,0,R/2*sin(pi/4),R/2];

% mapping titik2 dengan transformasi gauss
nodex=zeros(m+1);
nodey=zeros(m+1);
for j=1:m+1
    for i=1:m+1
        s=gs(i);
        t=gs(j);
        N1=1/4*(1-s)*(1-t);
        N2=1/4*(1+s)*(1-t);
        N3=1/4*(1+s)*(1+t);
        N4=1/4*(1-s)*(1+t);
        N=[N1 N2 N3 N4];
        nodex(i,j)=N*xn.';
        nodey(i,j)=N*yn.';
    end
end
% labelling nomor nodal untuk inner circle
t=0;
nodeID2=zeros(m+1);
for i=m+1:-1:1
    for j=1:i-1
        t=t+1;
        nodeID2(i,j)=t;
    end
    t=t+1;
    nodeID2(i,i)=t;
    for j=i-1:-1:1
        t=t+1;
        nodeID2(j,i)=t;
    end
end

% labelling nomor element untuk inner circle
k=0;
EL2=zeros(m*m,ELnode);
for i=m:-1:1
    for j=1:i-1
        k=k+1;
        EL2(k,:)=[nodeID2(i,j) nodeID2(i+1,j) nodeID2(i+1,j+1) nodeID2(i,j+1)];
    end
    k=k+1;
    EL2(k,:)=[nodeID2(i,i) nodeID2(i+1,i) nodeID2(i+1,i+1) nodeID2(i,i+1)];
    for j=i-1:-1:1
        k=k+1;
        EL2(k,:)=[nodeID2(j,i) nodeID2(j+1,i) nodeID2(j+1,i+1) nodeID2(j,i+1)];
    end    
end
node2(nodeID2(:),:)=[nodex(:),nodey(:)];


% remove overlapping node between inner part and outer part
node1(end-(n):end,:)=[];
EL2=EL2+size(node1,1);
%combine node and element on the inner and outer part
node=[node1;node2];
EL=[EL1;EL2];

%% restrain support
RS=zeros(size(node,1),un); % preallocation boundary matrix
RSnx=node(:,2)==0; % boundary node on x line
RSny=node(:,1)==0; % boundary node on y line
RSnr=(1:n+1).'; % boundary node on circle line

% assign boundary type on matrix boundary
for i=1:un
    if RStype(1,i)==1
        RS(RSnx,i)=RStype(1,i);
    end
    if RStype(2,i)==1
        RS(RSny,i)=RStype(2,i);
    end
    if RStype(3,i)==1
        RS(RSnr,i)=RStype(3,i);
    end
end

RS=[[1:size(RS,1)].' RS];
end