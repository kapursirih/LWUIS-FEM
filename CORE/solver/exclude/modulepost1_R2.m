function [N_node,M_node,T_node,chi_node,gm_node]=modulepost1_R2(type_EL,ndof,EL,node,n_avg,u_node,mat,type_n)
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
N_node1=zeros(size(node,1),3); % moment's node zero matrix
M_node1=zeros(size(node,1),3); % moment's node zero matrix
T_node1=zeros(size(node,1),2); % shear's node zero matrix
N_EL=zeros([size(EL),3]); % moment's element zero matrix
M_EL=zeros([size(EL),3]); % moment's element zero matrix
T_EL=zeros([size(EL),2]); % shear's element zero matrix
n_node1=zeros(size(node,1),1); %node's count zero matrix
r=1; gs=[-r -r; r -r; r r; -r r];
for i=1:size(EL,1) %loop for sg assign to Sg (stress element matrix)
  ni=EL(i,:); %IDnodes on selected element
  xyz_EL=node(ni,:); %get coordinate [x,y] list on selected element
  u_EL=reshape(u_node(ni,:).',[],1); % get DOF-style displacement on selected element
  n_avg_EL=n_avg(ni,:);
  switch type_EL
    case "MITC24 TZ" % experimental
      [B,~] = B_MITC24(xyz_EL,mat,type_n,gs);
    case "MITC24N TZ" % experimental
      [B,~] = B_MITC24N(xyz_EL,mat,type_n,gs);
    case "MITC20" % experimental
      [B,~] = B_MITC20(xyz_EL,mat,type_n,gs);
    case "MITC20N" % experimental
      [B,~] = B_MITC20N(xyz_EL,mat,type_n,gs);
      
    case "DKQ24 TZ" % experimental
      [B,~] = B_DKQ24(xyz_EL,mat,type_n,gs);
    case "DKQ24N TZ" % experimental
      [B,~] = B_DKQ24N(xyz_EL,mat,type_n,gs);
    case "DKQ20" % experimental
      [B,~] = B_DKQ20(xyz_EL,mat,type_n,gs);
    case "DKQ20N" % experimental
      [B,~] = B_DKQ20N(xyz_EL,mat,type_n,gs);
    case "DKQ24 FP TZ" % experimental
      [B,~] = B_DKQ24_FP(xyz_EL,mat,type_n,gs);
    case "DKQ24N FP TZ" % experimental
      [B,~] = B_DKQ24N_FP(xyz_EL,mat,type_n,gs);
    case "DKQ24 TZ0" % experimental
      [B,~] = B_DKQ24(xyz_EL,mat,type_n,gs);
      
    case "DKMQ24 TZ" % experimental
      [B,~] = B_DKMQ24(xyz_EL,mat,type_n,gs);
    case "DKMQ24N TZ" % experimental
      [B,~] = B_DKMQ24N(xyz_EL,mat,type_n,gs);
    case "DKMQ20" % experimental
      [B,~] = B_DKMQ20(xyz_EL,mat,type_n,gs);
    case "DKMQ20N" % experimental
      [B,~] = B_DKMQ20N(xyz_EL,mat,type_n,gs);
    case "DKMQ20 AVG" % experimental
      [B,~] = B_DKMQ20_AVG(xyz_EL,n_avg_EL.',mat,type_n,gs);
    case "DKMQ24 TZ0" % experimental
      [B,~] = B_DKMQ24(xyz_EL,mat,type_n,gs);
      
    case "BKWA24 TZ" % experimental
      [B,~] = B_BKWA24(xyz_EL,mat,type_n,gs);
    case "BKWA24N TZ" % experimental
      [B,~] = B_BKWA24N(xyz_EL,mat,type_n,gs);
      case "BKWA24N TZ REAL" % experimental
      [B,~] = B_BKWA24N(xyz_EL,mat,type_n,gs);      
    case "BKWA24NS TZ" % experimental
      [B,~] = B_BKWA24NS(xyz_EL,mat,type_n,gs);
    case "BKWA20" % experimental
      [B,~] = B_BKWA20(xyz_EL,mat,type_n,gs);
    case "BKWA20N" % experimental
      [B,~] = B_BKWA20N(xyz_EL,mat,type_n,gs);
    case "BKWA20NS" % experimental
      [B,~] = B_BKWA20NS(xyz_EL,mat,type_n,gs);
    case "BKWA20S" % experimental
      [B,~] = B_BKWA20S(xyz_EL,mat,type_n,gs);
    case "BKWA24N TZ OLD" % experimental
      [B,~] = B_BKWA24N_OLD(xyz_EL,mat,type_n,gs);
    case "BKWA24N TZ0" % experimental
      [B,~] = B_BKWA24N(xyz_EL,mat,type_n,gs);
    case "BKWA24N FP TZ" % experimental
      [B,~] = B_BKWA24N_FP(xyz_EL,mat,type_n,gs);
      
    case "BKWA24N TZ T241215" % experimental
      [B,~] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
    case "BKWA24N TZ0 T241215" % experimental
      [B,~] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
    case "BKWA24N TZ AVG T241215" % experimental
      [B,~] = B_BKWA24N_AVG_T241215(xyz_EL,mat,type_n,n_avg_EL.');
      
      
      % CASE USING FODHIL MODIFICATION
    case "BKWA24 TZ F" % experimental
      [B,~] = B_BKWA24(xyz_EL,mat,type_n,gs);
    case "BKWA24N TZ F" % experimental
      [B,~] = B_BKWA24N(xyz_EL,mat,type_n,gs);
    case "BKWA24NS TZ F" % experimental
      [B,~] = B_BKWA24NS(xyz_EL,mat,type_n,gs);
    case "BKWA20 F" % experimental
      [B,~] = B_BKWA20(xyz_EL,mat,type_n,gs);
    case "BKWA20N F" % experimental
      [B,~] = B_BKWA20N(xyz_EL,mat,type_n,gs);
    case "BKWA20NS F" % experimental
      [B,~] = B_BKWA20NS(xyz_EL,mat,type_n,gs);
    case "BKWA20S F" % experimental
      [B,~] = B_BKWA20S(xyz_EL,mat,type_n,gs);
    case "BKWA24N TZ BATOZ" % experimental
      [B,~] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
    case "BKWA24NS TZ BATOZ" % experimental
      [B,~] = B_BKWA24NS_T241220(xyz_EL,mat,type_n);
    case "BKWA24NO TZ BATOZ" % experimental
      [B,~] = B_BKWA24NS_T241220(xyz_EL,mat,type_n);      
    case "DKQ24 TZ BATOZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];    
      [B,~] = B_DKQ24(xyz_EL,mat,type_n,gs);
     case "MITC24 TZ BATOZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];   
      [B,~] = B_MITC24(xyz_EL,mat,type_n,gs);     
      
    case "BKWA24N TZ0 KATILI" % experimental
      [B,~] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
    case "BKWA24NS TZ0 KATILI" % experimental
      [B,~] = B_BKWA24NS_T241220(xyz_EL,mat,type_n);
          case "DKQ24 TZ0 KATILI" % experimental
      [B,~] = B_DKQ24(xyz_EL,mat,type_n,gs);
%       [B,dA_recap] = B_DKQ24_AVG(xyz_EL,n_avg_EL.',mat,type_n,gs);
    case "EXPERIMENT" % experimental
      [B,~] = DKMQ24_TZ0.calc_B(xyz_EL,mat,type_n,gs);      
      
  end
  [N,M,T]=M_shell_V0(mat,B,u_EL);
  n_node1(ni,:)=n_node1(ni,:)+1; % nodecount of result (for averaging)
  N_node1(ni,:)=N_node1(ni,:)+N; % accumulating axial in the same node
  M_node1(ni,:)=M_node1(ni,:)+M; % accumulating moment in the same node
  T_node1(ni,:)=T_node1(ni,:)+T; % accumulating shear in the same node
end

N_node=N_node1./n_node1; % averaging moment based on nodecount
M_node=M_node1./n_node1; % averaging moment based on nodecount
T_node=T_node1./n_node1; % averaging shear based on nodecount

chi_node=[mat.Hb\M_node.'].'; % averaging curvature
gm_node=[mat.Hs\T_node.'].'; % averaging shear

end

