
function [n_nod,num_nod,t_1_nod,t_2_nod]=func_avg_norm(EL,node)
% NOTES/COMMMENT
% This module is calculating as follows:
% calculate Moment, and shear
% calculate bending curvature and shear curvature
%
% VARIABLE
% EL      : element matrix [IDnode1 IDnode2 IDnode3 ....]
% node    : node matrix [coord_x coordy]

% generate moment and shear
n_nod=zeros(size(node,1),3); % moment's node zero matrix
num_nod=zeros(size(node,1),1); %node's count zero matrix
for i=1:size(EL,1) %loop for sg assign to Sg (stress element matrix)
    ni=EL(i,:); %IDnodes on selected element
    xyz_EL=node(ni,:); %get coordinate [x,y] list on selected element
    n_e=normal_DKMQ24(xyz_EL);
    n_nod(ni,:)=n_nod(ni,:)+n_e; % accumulating moment in the same node
    num_nod(ni,:)=num_nod(ni,:)+1; % nodecount of result (for averaging)
end
n_nod=n_nod./num_nod; % averaging moment based on nodecount

[t_1_nod,t_2_nod]=func_vec_t_V1(n_nod.'); 
end



