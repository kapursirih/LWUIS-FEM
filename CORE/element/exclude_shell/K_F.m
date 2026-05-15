
function [K_EL,F_EL]=K_F(xyz_EL,ndof,mat,fb,coef_fic,type_n)

scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Ds;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = DKMQ24_TZ0.B_DKMQ24(xyz_EL,mat,type_n,gs);
      [Bx_thtz,By_thtz,Bbar_thtz,dA_recap] = DKMQ24_TZ0.B_TZ0(xyz_EL,mat,type_n,gs);
      [K_EL]=DKMQ24_TZ0.K_shell_V0(mat,dA_recap,B,ndof);
      [K_tzx]=DKMQ24_TZ0.K_fic_V0(dA_recap,scaling.alpha,Bx_thtz);
      [K_tzy]=DKMQ24_TZ0.K_fic_V0(dA_recap,scaling.alpha,By_thtz);
      [K_tzbar]=DKMQ24_TZ0.K_fic_V0(dA_recap,scaling.alphabar,Bbar_thtz);
      K_fic=K_tzx+K_tzy+K_tzbar;
      [K_EL]=K_EL+K_fic;
      [F_EL]=DKMQ24_TZ0.F_shell(dA_recap,fb,ndof);
end