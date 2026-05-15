% clear
% clc
% tic
% ndof=3;
% mesh=32;
% L=1;
% RStype=[0 0 0
%   0 0 0
%   1 1 1
%   1 1 1
%   ];
% [nodeID,node,EL,RS]=test(ndof,mesh,L,RStype);
% 
% trimesh(EL,node(:,1),node(:,2),node(:,2))

function [nodeID,node,EL,RS]=func_platsq_4n_Lplate(ndof,mesh,L,RStype)

%shape function
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)];
dN=@(s,t) 1/4*[(-1+t) (1-t) (1+t) (-1-t);
  (-1+s) (-1-s) (1+s) (1-s)];
reg_point={[0 0; L/2 0; L/2 L/2; 0 L/2];
  [0 L/2; L/2 L/2; L/2 L; 0 L];
  [L/2 0; L 0; L L/2; L/2 L/2];};

% xi eta isoparametric coordinate
[t,s]=meshgrid(linspace(-1,1,mesh+1));

% region and node ID
% nodeID is consist all the ID needed in that region zone
% regionID is consist only essential ID in that region zone
% in other word, regionID is unique between the region zone.
regID=cell(3,1);
regID{1}=reshape(1:(mesh+1)*(mesh+1),[(mesh+1) (mesh+1)]);
nodeID(:,:,1)=regID{1};
regID{2}=reshape(1:(mesh+1)*(mesh),[(mesh+1) (mesh)])+nodeID(end);
nodeID(:,:,2)=[regID{1}(:,end) regID{2}];
regID{3}=reshape(1:(mesh)*(mesh+1),[(mesh) (mesh+1)])+nodeID(end);
nodeID(:,:,3)=[regID{1}(end,:); regID{3}];

% x and y map coordinate
x_map=cell(3,1); y_map=cell(3,1);
for k=1:size(reg_point,1)
  for j=1:size(s,1)
    for i=1:size(s,2)
      Nst=N(s(j,i),t(j,i));
      x_map{k}(j,i)=Nst*reg_point{k}(:,1);
      y_map{k}(j,i)=Nst*reg_point{k}(:,2);
    end
  end
end
x_map{2}(:,1)=[]; x_map{3}(1,:)=[]; %remove intersect node for uniqueness
y_map{2}(:,1)=[]; y_map{3}(1,:)=[]; %remove intersect node for uniqueness


% element connectivity
EL=zeros(mesh^2,4);
loop=0;
for i=1:3
  for j=1:mesh
    for k=1:mesh
      loop=loop+1;
      EL(loop,:)=[nodeID(k,j,i) nodeID(k+1,j,i) nodeID(k+1,j+1,i) nodeID(k,j+1,i)];
    end
  end
end

% list of x and y node coordinate
x_node=cell(3,1); y_node=cell(3,1);
for i=1:3
  x_node{i}=x_map{i}(:);
  y_node{i}=y_map{i}(:);
end
node=[cell2mat(x_node) cell2mat(y_node)];



%% generate restrain
for i=3:-1:1
regRS{i}=zeros([size(regID{i}) ndof]);
end
for k=1:ndof
  if RStype(1,k)==1
    regRS{1}(:,1,k)=RStype(1,k);
    regRS{3}(:,1,k)=RStype(1,k);
  end
  if RStype(2,k)==1
    regRS{1}(1,:,k)=RStype(2,k);
    regRS{2}(1,:,k)=RStype(2,k);
  end
  if RStype(3,k)==1
    regRS{2}(:,end,k)=RStype(3,k);
  end
  if RStype(4,k)==1
    regRS{3}(end,:,k)=RStype(4,k);
  end
end

for i=3:-1:1
  RS{i,1}=[regID{i}(:) reshape(regRS{i},[],ndof)];
end
RS=cell2mat(RS);
% trimesh(EL,x_node(:),y_node(:),x_node(:))
end

