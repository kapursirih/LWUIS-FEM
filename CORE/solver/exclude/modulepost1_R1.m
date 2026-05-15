function [M_nod,T_nod,Chi_nod,Gm_nod]=modulepost1_R1(type_EL,ndof,EL,node,u_node,Hmat,Dmat,v,h)
% NOTES/COMMMENT
% This module is calculating as follows:
% calculate Moment, and shear
% calculate bending curvature and shear curvature
%
% VARIABLE
% type_EL : type of element name ('DSQK','BAK-A','BAK-B')
% ndof    : number of degree of freedom
% EL      : element matrix [IDnode1 IDnode2 IDnode3 ....]
% node    : node matrix [coord_x coordy]
% u       : displacement on dof style [dof1 dof2 dof3 ...]
% Hb      : bending strain - stress relationship matrix
% Hs      : shear strain - stress relationship matrix
% Dmat    : material constitutive matrix [Dm Dmb Db Ds]
% v       : poisson ratio

% generate moment and shear
M_nod=zeros(size(node,1),3); % moment's node zero matrix
T_nod=zeros(size(node,1),2); % shear's node zero matrix
M_EL=zeros([size(EL),3]); % moment's element zero matrix
T_EL=zeros([size(EL),2]); % shear's element zero matrix
num_nod=zeros(size(node,1),1); %node's count zero matrix
for i=1:size(EL,1) %loop for sg assign to Sg (stress element matrix)
  ni=EL(i,:); %IDnodes on selected element
  xy_EL=node(ni,:); %get coordinate [x,y] list on selected element
  u_EL=reshape(u_node(ni,:).',[],1); % get displacement on selected element
  for j=1:size(ni,2) %loop for all node on selected element
    xy_node=node(EL(i,j),:); %get  coordinate x on node target
    switch type_EL
      case 'MITC4'
        [M_nod1,T_nod1]=M_MITC4(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'DSQ'
        [M_nod1,T_nod1]=M_DSQ(xy_EL,xy_node,u_EL,Hmat,Dmat,v);
      case 'DSQK'
        [M_nod1,T_nod1]=M_DSQK(xy_EL,xy_node,u_EL,Hmat,Dmat,v);
      case 'BWQ'
        [M_nod1,T_nod1]=M_BWQ(xy_EL,xy_node,u_EL,Hmat,Dmat,v,h);
      case 'BAK-A'
        [M_nod1,T_nod1]=M_BAKA(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'BAK-B'
        [M_nod1,T_nod1]=M_BAKB(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'Q4Gms'
        [M_nod1,T_nod1]=M_Q4Gms(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'Q4Gms+'
        [M_nod1,T_nod1]=M_Q4Gmsp(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'DKMQ'
        [M_nod1,T_nod1]=M_DKMQ(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'DKMQ-KL'
        [M_nod1,T_nod1]=M_DKMQ_KL(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'DKMT-KL'
        [M_nod1,T_nod1]=M_DKMT_KL(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'DKMT-FF'
        [M_nod1,T_nod1]=M_DKMT_FF(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'T3gm_s'
        [M_nod1,T_nod1]=M_T3gm_s(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'T3gm_s+'
        [M_nod1,T_nod1]=M_T3gm_s_plus(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'T3gm_r'
        [M_nod1,T_nod1]=M_T3gm_r(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'T3gm_r+'
        [M_nod1,T_nod1]=M_T3gm_r_plus(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'MITC3'
        [M_nod1,T_nod1]=M_MITC3(xy_EL,xy_node,u_EL,Hmat);
      case 'MITC3+'
        [M_nod1,T_nod1]=M_MITC3_plus(xy_EL,xy_node,u_EL,Hmat);
      case 'DST'
        [M_nod1,T_nod1]=M_DST(xy_EL,xy_node,u_EL,Hmat,Dmat,v);
      case 'DSTK'
        [M_nod1,T_nod1]=M_DSTK(xy_EL,xy_node,u_EL,Hmat,Dmat,v);
      case 'DKMT'
        [M_nod1,T_nod1]=M_DKMT(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'BAKT'
        [M_nod1,T_nod1]=M_BAKT(xy_EL,xy_node,u_EL,Hmat,Dmat);
    end
    M_nod(EL(i,j),:)=M_nod(EL(i,j),:)+M_nod1.'; % accumulating moment in the same node
    T_nod(EL(i,j),:)=T_nod(EL(i,j),:)+T_nod1.'; % accumulating shear in the same node
    M_EL(i,j,:)=reshape(M_nod1,1,1,[]); % recap moment in element style
    T_EL(i,j,:)=reshape(T_nod1,1,1,[]); % recap shear in element style
    num_nod(EL(i,j),:)=num_nod(EL(i,j),:)+1; % nodecount of result (for averaging)
  end
end
M_nod=M_nod./num_nod; % averaging moment based on nodecount
T_nod=T_nod./num_nod; % averaging shear based on nodecount
Chi_nod=[Hmat{3}\M_nod.'].'; % averaging curvature
Gm_nod=[Hmat{4}\T_nod.'].'; % averaging shear
end

