%{ 
clear; clc; tic; close all; format short

A=500 %length of the rectangular on the x-axis
B=400
mesh_a=8 % mesh
mesh_b=4
RStype=[
  0 0 1 1 0 0   %down
  0 0 0 0 1 0   %right
  0 0 0 1 0 0 %up
  0 0 1 0 1 0];   %left

ndof=6;

[nodeID,node,EL,RS,RSmap]=trial(ndof,mesh_a,mesh_b,A,B,RStype);
% node=func_tranform_rot(node,pi()/2);

figure; plot1=trisurf(EL,node(:,1),node(:,2),node(:,3));  view(0,90); axis equal; plot1.FaceColor='none';
% xlim([0 500])
% ylim([0 500])
% xticks(0:100:500)
% yticks(0:100:500)
%}

function [nodeID,node,EL,RS,RSmap,nodemap]=func_platsq_4n_distort_incr_var1b(ndof,mesh_a,mesh_b,A,B,RStype)

% Lr=1/2; % ratio of length
angle=0/180*pi(); % angle of skew transformation in radian
% mesh_b=Lr*mesh_a; % mesh on the y-axis side
% B=Lr*A; % length of y-axis side
r_mod=1; % modifier on the ratio of the mesh increment

% dLx1=cumsum([0 1:1:mesh_a]*r_mod); % ratio between mesh increment from smallest to largest
% dLx1=cumsum([0 mesh_a:-1:1]*r_mod); % ratio between mesh increment from smallest to largest
dLx1=cumsum([0 ones(1,mesh_a)]*r_mod); % ratio between mesh increment from smallest to largest
dLx1=dLx1/dLx1(end); % convert mesh ratio to coordinate and normalized to rectangular from smallest to largest mesh

% dLx2=cumsum([0 mesh_a:-1:1]*r_mod); % ratio between mesh increment from smallest to largest
% dLx2=cumsum([0 1:1:mesh_a]*r_mod); % ratio between mesh increment from smallest to largest
dLx2=cumsum([0 ones(1,mesh_a)]*r_mod); % ratio between mesh increment from smallest to largest
dLx2=dLx2/dLx2(end); % convert mesh ratio to coordinate and normalized to rectangular from smallest to largest mesh

dLy1=cumsum([0 1:1:mesh_b]*r_mod); % ratio between mesh increment from largest to smallest
% dLy1=cumsum([0 mesh_b:-1:1]*r_mod); % ratio between mesh increment from largest to smallest
% dLy1=cumsum([0 ones(1,mesh_b)]*r_mod); % ratio between mesh increment from smallest to largest
dLy1=dLy1/dLy1(end); % convert mesh ratio to coordinate and normalized to rectangular from largest to smallest mesh

dLy2=cumsum([0 mesh_b:-1:1]*r_mod); % ratio between mesh increment from largest to smallest
% dLy2=cumsum([0 1:1:mesh_b]*r_mod); % ratio between mesh increment from largest to smalles
% dLy2=cumsum([0 ones(1,mesh_b)]*r_mod); % ratio between mesh increment from smallest to largest
dLy2=dLy2/dLy2(end); % convert mesh ratio to coordinate and normalized to rectangular from largest to smallest mesh


% calculate coordinate of each node and create map coordinate matrix
sz=zeros(mesh_a+1,mesh_b+1);
x=sz; y=sz; z=sz;
for j=1:mesh_b+1 % increment of each line (move aligned to y axis)
  for i=1:mesh_a+1 % increment of each line (move aligned to x axis)
    Lx1=dLx1(i)*A; % distance from y-axis to node of bottom side
    Lx2=dLx2(i)*A; % distance from y-axis to node of top side
    Ly1=dLy1(j)*B; % distance from x-axis to node of left side
    Ly2=dLy2(j)*B; % distance from x-axis to node of right side
    if j==1 % exception for bottom side (Lx1_i,0)
      x(i,j)=Lx1;
      y(i,j)=0;
    elseif j==mesh_b+1 % exception for top side (Lx2_i,B)
      x(i,j)=Lx2;
      y(i,j)=B;
    elseif i==1 % exception for left side (0,Ly1_j)
      x(i,j)=0;
      y(i,j)=Ly1;
    elseif i==mesh_a+1 % exception for right side (A,Ly2_j)
      x(i,j)=A;
      y(i,j)=Ly2;
    else
      % direction solution for linear_function_1 and linear_function_2
%       x(i,j) = (Ly1 - (B*Lx1)/(Lx1 - Lx2))/((Ly1 - Ly2)/A - B/(Lx1 - Lx2));
%       y(i,j) =(B*(Lx1 - (Ly1 - (B*Lx1)/(Lx1 - Lx2))/((Ly1 - Ly2)/A - B/(Lx1 - Lx2))))/(Lx1 - Lx2);
      
      x(i,j)=Lx1 + ((Lx1 - (A*Ly1)/(Ly1 - Ly2))*(Lx1 - Lx2))/(B*(A/(Ly1 - Ly2) - (Lx1 - Lx2)/B));
y(i,j) = -(Lx1 - (A*Ly1)/(Ly1 - Ly2))/(A/(Ly1 - Ly2) - (Lx1 - Lx2)/B);
      
    end
  end
end

nodemap=zeros(mesh_a+1,mesh_b+1,3);
nodemap(:,:,1)=x;
nodemap(:,:,2)=y;
nodemap(:,:,3)=z;

node=[x(:) y(:) z(:)]; % in a node style matrix
nodeID=reshape(1:numel(x),size(y));  %ID of node mapping

% skew transformation
ky=cos(angle); ks=tan(angle);
node= [([1 ks; 0 1]*([1 0; 0 ky]*node(:,1:2).')).' node(:,3)];


% element generator
EL=zeros(mesh_a*mesh_b,4);
loop=0;
for j=1:mesh_b
    for i=1:mesh_a
        loop=loop+1;
        EL(loop,:)=[nodeID(i,j) nodeID(i+1,j) nodeID(i+1,j+1) nodeID(i,j+1)];
    end
end

% generate restrain
RSmap=zeros([size(x),ndof]);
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
