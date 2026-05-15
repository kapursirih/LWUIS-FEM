function [K,lm]=modulecore2_R3(type_EL,ndof,EL,node,n_avg,BC,mat,scaling,mode,type_n)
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
    
    case "MITC24 TZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);
    case "MITC24N TZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);        
    case "MITC20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC20(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);
    case "MITC20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC20N(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);       

      
    case "DKQ24 TZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);      
    case "DKQ24N TZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);   
    case "DKQ20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ20(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);
    case "DKQ20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ20N(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);         
      
    case "DKMQ24 TZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);      
    case "DKMQ24N TZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);   
    case "DKMQ20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ20(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);
    case "DKMQ20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ20N(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);      
    case "DKMQ20 AVG" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ20_AVG(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);      

    case "BKWA24 TZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);      
    case "BKWA24N TZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);   
    case "BKWA24NS TZ" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24NS(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1B(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);         
    case "BKWA20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);
    case "BKWA20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20N(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);      
    case "BKWA20NS" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20NS(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1B(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);         
    case "BKWA20S" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20S(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1B(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);
    case "BKWA24N TZ OLD" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N_OLD(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);         
      
% CASE USING FODHIL MODIFICATION
    case "BKWA24 TZ F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);      
    case "BKWA24N TZ F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);   
    case "BKWA24NS TZ F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24NS(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2B(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);         
    case "BKWA20 F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);
    case "BKWA20N F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20N(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);      
    case "BKWA20NS F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20NS(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2B(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);         
    case "BKWA20S F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20S(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2B(mat,dA_recap,B,ndof);
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);      
      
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