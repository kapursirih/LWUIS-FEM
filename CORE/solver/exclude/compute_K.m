function [K]=compute_K(type_EL,ndof,EL,node,n_avg,mat,coef_fic,type_n)

%% stiffness matrix and force matrix due selfweight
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
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "MITC24N TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "MITC20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC20(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
    case "MITC20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC20N(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      
    case "DKQ24 TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "DKQ24N TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "DKQ20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ20(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
    case "DKQ20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ20N(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      
    case "DKMQ24 TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "DKMQ24N TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "DKMQ20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ20(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
    case "DKMQ20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ20N(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
    case "DKMQ20 AVG" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ20_AVG(xyz_EL,n_avg_EL.',mat,type_n,gs);
      [K_EL]=K_shell_V0(mat,dA_recap,B,ndof);
      
    case "BKWA24 TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "BKWA24N TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "BKWA24NS TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24NS(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1B(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "BKWA20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
    case "BKWA20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20N(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
    case "BKWA20NS" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20NS(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1B(mat,dA_recap,B,ndof);
    case "BKWA20S" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20S(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1B(mat,dA_recap,B,ndof);
      
    case "BKWA24N TZ OLD" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N_OLD(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "BKWA24N TZ0" % experimental
      scaling.alpha=mat.Db*coef_fic(1);
      scaling.alphabar=mat.Ds*coef_fic(2);
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N(xyz_EL,mat,type_n,gs);
      [Bx_thtz,By_thtz,Bbar_thtz,dA_recap] = B_TZ0(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      [K_tzx]=K_fic_V0(dA_recap,scaling.alpha,Bx_thtz);
      [K_tzy]=K_fic_V0(dA_recap,scaling.alpha,By_thtz);
      [K_tzbar]=K_fic_V0(dA_recap,scaling.alphabar,Bbar_thtz);
      K_fic=K_tzx+K_tzy+K_tzbar;
      [K_EL]=K_EL+K_fic;
      
      % CASE USING FODHIL MODIFICATION
    case "BKWA24 TZ F" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "BKWA24N TZ F" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "BKWA24NS TZ F" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24NS(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2B(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
    case "BKWA20 F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
    case "BKWA20N F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20N(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2A(mat,dA_recap,B,ndof);
    case "BKWA20NS F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20NS(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2B(mat,dA_recap,B,ndof);
    case "BKWA20S F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20S(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V2B(mat,dA_recap,B,ndof);
      
    case "TZ0" % experimental
      scaling.alpha=mat.Db*coef_fic(1);
      scaling.alphabar=mat.Ds*coef_fic(2);
      
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [Bx_thtz,By_thtz,Bbar_thtz,dA_recap] = B_TZ0(xyz_EL,mat,type_n,gs);
      [K_tzx]=K_fic_V0(dA_recap,scaling.alpha,Bx_thtz);
      [K_tzy]=K_fic_V0(dA_recap,scaling.alpha,By_thtz);
      [K_tzbar]=K_fic_V0(dA_recap,scaling.alphabar,Bbar_thtz);
      K_fic=K_tzx+K_tzy+K_tzbar;
      [K_EL]=K_fic;
    case "TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B_thtz,dA_recap] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_fic;
    case "BKWA24N TZ T241215" % experimental
      scaling.alpha=coef_fic(1)*mat.Ds;
      scaling.alphabar=coef_fic(2)*mat.Ds;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      
      [B,dA_recap] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      
      [B_thtz] = B_TZ_241217(xyz_EL);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      
      [K_EL]=K_EL+K_fic;
    case "BKWA24N TZ0 T241215" % experimental
      scaling.alpha=mat.Db*coef_fic(1);
      scaling.alphabar=mat.Ds*coef_fic(2);
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      
%       [Bx_thtz,By_thtz,Bbar_thtz] = B_TZ0_241217(xyz_EL,type_n);
      [Bx_thtz,By_thtz,Bbar_thtz,dA_full] = B_TZ0(xyz_EL,mat,type_n,gs);
      
      [K_tzx]=K_fic_V0(dA_recap,scaling.alpha,Bx_thtz);
      [K_tzy]=K_fic_V0(dA_recap,scaling.alpha,By_thtz);
      [K_tzbar]=K_fic_V0(dA_recap,scaling.alphabar,Bbar_thtz);
      K_fic=K_tzx+K_tzy+K_tzbar;
      
      [K_EL]=K_EL+K_fic;
    case "BKWA24N TZ AVG T241215" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N_AVG_T241215(xyz_EL,mat,type_n,n_avg_EL.');
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      
      
      [B_thtz] = B_TZ_241217(xyz_EL);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      
      [K_EL]=K_EL+K_fic;
      
      
      
  end
  id_K=id_K(end)+(1:numel(idcol_K));
  Krow(id_K)=idrow_K(:);
  Kcol(id_K)=idcol_K(:);
  Kval(id_K)=K_EL(:);
end
K=sparse(Krow,Kcol,Kval,ndof*size(node,1).',ndof*size(node,1).');
