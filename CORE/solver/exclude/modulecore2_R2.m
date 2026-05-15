function [K,lm]=modulecore2_R2(type_EL,ndof,EL,node,n_avg,BC,mat,scaling,mode)
% NEWEST UPDATE
% for free vibration case
% lm      : eigen value
%
% VARIABLE
% depend on this variable input :
% type_EL : type of element name ('DSQK','BAK-A','BAK-B')
% ndof    : number of degree of freedom
% EL      : element matrix [IDnode1 IDnode2 IDnode3 ....]
% node    : node matrix [coord_x coordy]
% n_avg   : normal average on node
% BC      : boundary condition on style2 [IDnode, IDdof, presc.displacement]
% Hb      : bending strain - stress relationship matrix
% Hs      : shear strain - stress relationship matrix
% Dmat    : material constitutive matrix [Dm Dmb Db Ds]
% v       : poisson ratio
% kap     : shear correction factor
% fb      : body force matrix [dof1;dof2;...]
% fn      : node force matrix [nodeID dof1 dof2....]
% fd      : distribute force (sinusoidal) - available soon
% rho     : mass matrix

% force matrix must be zero this time
fb=[0;0;0;0;0;0];
type_n=0; % forced to flat shell structure element

% stiffness matrix and force matrix due selfweight
% sz=zeros(sum((sum(EL~=0,2)*ndof).^2,1),1);
sz=zeros(size(EL,1)*(size(EL,2)*ndof)^2,1); % size of sparse input matrix
Krow=sz; Kcol=sz; Kval=sz; id_K=0; % make sparse input matrix and start ID from zero
for i=1:size(EL,1) %loop for kl assign to Kg (global stiffness matrix)
  ni=EL(i,:);
  index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
  idcol_K=repmat(index(:).',numel(index.'),1); %column map for stiffness sparse
  idrow_K=repmat(index(:),1,numel(index)); % row map for stiffness sparse
  xyz_EL=node(ni,1:3); %get coordinate [x,y,z] list on selected element
  n_avg_EL=n_avg(ni,:);
  switch type_EL
            case 'thtz3'
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_thtz2(xyz_EL,mat,type_n,gs);
      [K_EL]=K_thtz(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
        case 'thtz2'
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_thtz2(xyz_EL,mat,type_n,gs);
      [K_EL]=K_thtz2(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'thtz'
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_thtz(xyz_EL,mat,type_n,gs);
      [K_EL]=K_thtz(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'macneal' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24_R1(xyz_EL,mat,type_n,gs);
      
      [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);      
      
    case 'DKMQ20'
%       type_n=1;
      [K_EL,F_EL]=K_DKMQ20_R1(xyz_EL,mat,fb,type_n);
    case 'DKMQ20 R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [Bm_recap,Bb_recap,Bs_recap,dA_recap] = B_DKMQ20_R1(xyz_EL,mat,type_n,gs);
      [K_EL]=K_DKMQ20_R1(mat,dA_recap,Bm_recap,Bb_recap,Bs_recap);
      [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
    case 'DKMQ20N R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [Bm_recap,Bb_recap,Bs_recap,dA_recap] = B_DKMQ20N_R1(xyz_EL,mat,type_n,gs);
      [K_EL]=K_DKMQ20_R1(mat,dA_recap,Bm_recap,Bb_recap,Bs_recap);
      [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
    case 'DKMQ20 AVG R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [Bm_recap,Bb_recap,Bs_recap,dA_recap] = B_DKMQ20_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_DKMQ20_R1(mat,dA_recap,Bm_recap,Bb_recap,Bs_recap);
      [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
    case 'DKMQ20N AVG R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [Bm_recap,Bb_recap,Bs_recap,dA_recap] = B_DKMQ20N_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_DKMQ20_R1(mat,dA_recap,Bm_recap,Bb_recap,Bs_recap);
      [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
    case 'BKWA20 R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [Bm_recap,Bb_u_recap,Bb_dlt_recap,...
        Bs_u_recap,Bs_dlt_recap,dA_recap] = B_BKWA20_R1(xyz_EL,mat,type_n,gs);
      [K_EL]=K_BKWA20_R1(mat,Bm_recap,Bb_u_recap,Bb_dlt_recap,...
        Bs_u_recap,Bs_dlt_recap,dA_recap);
      [F_EL]=F_DKMQ20_R1(dA_recap,fb,gs);
    case 'DKMQ20 AVG'
      [K_EL,F_EL]=K_DKMQ20_AVG(xyz_EL,n_avg_EL.',mat,fb);
    case 'DKMQ20N AVG'
      [K_EL,F_EL]=K_DKMQ20N_AVG(xyz_EL,n_avg_EL.',mat,fb);
    case 'DKMQ20N AVG V2'
      [K_EL,F_EL]=K_DKMQ20N_AVG_V2(xyz_EL,n_avg_EL.',mat,fb);
      
    case 'BKWA20'
      [K_EL,F_EL]=K_BKWA20(xyz_EL,mat,fb);
    case 'BKWA20S'
      [K_EL,F_EL]=K_BKWA20S(xyz_EL,mat,fb);
    case 'BKWA20 AVG'
      [K_EL,F_EL]=K_BKWA20_AVG(xyz_EL,n_avg_EL.',mat,fb);
    case 'BKWA20N AVG'
      [K_EL,F_EL]=K_BKWA20N_AVG(xyz_EL,n_avg_EL.',mat,fb);
    case 'BKWA20NS AVG'
      [K_EL,F_EL]=K_BKWA20NS_AVG(xyz_EL,n_avg_EL.',mat,fb);
    case 'DKMQ24'
      [K_EL,F_EL]=K_DKMQ24(xyz_EL,mat,fb,scaling);
    case 'DKMQ24 AVG'
      [K_EL,F_EL]=K_DKMQ24_AVG(xyz_EL,n_avg_EL.',mat,fb,scaling);
    case 'DKMQ24N AVG'
      [K_EL,F_EL]=K_DKMQ24N_AVG(xyz_EL,n_avg_EL.',mat,fb,scaling);
    case 'DKMQ24 AVG2'
      [K_EL,F_EL]=K_DKMQ24_AVG2(xyz_EL,n_avg_EL.',mat,fb,scaling);
    case 'DKMQ24 AVG3'
      [K_EL,F_EL]=K_DKMQ24_AVG3(xyz_EL,n_avg_EL.',mat,fb,scaling);
    case 'DKMQ24 v2'
      [K_EL,F_EL]=K_DKMQ24_v2(xyz_EL,mat,fb,scaling);
    case 'BKWA24'
      [K_EL,F_EL]=K_BKWA24(xyz_EL,mat,fb,scaling);
    case 'BKWA24 AVG'
      [K_EL,F_EL]=K_BKWA24_AVG(xyz_EL,n_avg_EL.',mat,fb,scaling);
    case 'BKWA24N AVG'
      [K_EL,F_EL]=K_BKWA24N_AVG(xyz_EL,n_avg_EL.',mat,fb,scaling);
    case 'BKWA24NS AVG'
      [K_EL,F_EL]=K_BKWA24NS_AVG(xyz_EL,n_avg_EL.',mat,fb,scaling);
    case 'BKWA24 v2'
      [K_EL,F_EL]=K_BKWA24_v2(xyz_EL,mat,fb,scaling);
    case 'BKWA24 v3'
      [K_EL,F_EL]=K_BKWA24_v3(xyz_EL,mat,fb,scaling);
    case 'BKWA24 v4'
      [K_EL,F_EL]=K_BKWA24_v4(xyz_EL,mat,fb,scaling);
    case 'BKWA24 v4AVG1'
      [K_EL,F_EL]=K_BKWA24_v4AVG1(xyz_EL,n_avg_EL.',mat,fb,scaling);
    case 'BKWA24 v4AVG2'
      [K_EL,F_EL]=K_BKWA24_v4AVG2(xyz_EL,n_avg_EL.',mat,fb,scaling);
    case 'BKWA24 v5'
      [K_EL,F_EL]=K_BKWA24_v5(xyz_EL,mat,fb,scaling);
      
      
    case 'DKQ24 R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ24_R1(xyz_EL,mat,type_n,gs);
      [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'DKMQ24 R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24_R1(xyz_EL,mat,type_n,gs);
      [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'DKMQ24 AVG R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'DKMQ24N AVG R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24N_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'DKMQ24N R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24N_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_DKMQ24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'BKWA24 R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24_R1(xyz_EL,mat,type_n,gs);
      
      [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'BKWA24 AVG R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'BKWA24N AVG R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'BKWA24N2 AVG R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N2_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'BKWA24N R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N_R1(xyz_EL,mat,type_n,gs);
      [K_EL]=K_BKWA24_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'BKWA24NS AVG R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24NS_AVG_R1(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_BKWA24NS_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
    case 'BKWA24NS R1' % experimental
%       type_n=1;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24NS_R1(xyz_EL,mat,type_n,gs);
      [K_EL]=K_BKWA24NS_R1(mat,dA_recap,scaling,B);
      [F_EL]=F_DKMQ24_R1(dA_recap,fb,gs);
      
      
  end
  id_K=id_K(end)+(1:numel(idcol_K));
  Krow(id_K)=idrow_K(:);
  Kcol(id_K)=idcol_K(:);
  Kval(id_K)=K_EL(:);
end
K=sparse(Krow,Kcol,Kval,ndof*size(node,1).',ndof*size(node,1).');
M=eye(size(K));

% apply boundary condition 
fixdof=zeros(size(BC,1),1); % zero matrix of fixdof
for i=1:size(BC,1)
  ni=BC(i,1);% nodal boundary condition
  nn1=BC(i,2); % dof boundary condition
  index=(ndof*(ni-1))+nn1; % get the index of dof
  fixdof(i)=index; % store number dof on matrix fixdof
end

% calculate displacement
alldof=1:size(K,1); % all number of dof, depended by stiffness K size
freedof=setdiff(alldof,fixdof); % set difference to seek a freedof
Kr=K(freedof,freedof);

%free vibration
[eigvek,lm]=eigs(K,M,mode,'sm'); %eigen (V as Vector, D as Value)
lm=diag(lm).';

end