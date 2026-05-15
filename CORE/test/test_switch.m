switch type_EL
    
    case "MITC24 TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
    case "MITC24N TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
    case "MITC20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC20(xyz_EL,mat,type_n,gs);
    case "MITC20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_MITC20N(xyz_EL,mat,type_n,gs);
      
      
    case "DKQ24 TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
    case "DKQ24N TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap,rst] = B_DKQ24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
    case "DKQ20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ20(xyz_EL,mat,type_n,gs);
    case "DKQ20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ20N(xyz_EL,mat,type_n,gs);
    case "DKQ24 FP TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap,rst] = B_DKQ24_FP(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
    case "DKQ24N FP TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap,rst] = B_DKQ24N_FP(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
    case "DKQ24 TZ0" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Ds;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKQ24(xyz_EL,mat,type_n,gs);
      [Bx_thtz,By_thtz,Bbar_thtz,dA_recap] = B_TZ0(xyz_EL,mat,type_n,gs);
      
    case "DKMQ24 TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);

    case "DKMQ24N TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);

    case "DKMQ20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ20(xyz_EL,mat,type_n,gs);

    case "DKMQ20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ20N(xyz_EL,mat,type_n,gs);

    case "DKMQ20 AVG" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ20_AVG(xyz_EL,n_avg_EL.',mat,type_n,gs);

    case "DKMQ24 TZ0" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Ds;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_DKMQ24(xyz_EL,mat,type_n,gs);
      [Bx_thtz,By_thtz,Bbar_thtz,dA_recap] = B_TZ0(xyz_EL,mat,type_n,gs);
      
    case "BKWA24 TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);

    case "BKWA24N TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap,rst] = B_BKWA24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      [K_EL]=K_shell_V1A(mat,dA_recap,B,ndof);
      [K_fic]=K_fic_V0(dA_recap,scaling.alphabar,B_thtz);
      [K_EL]=K_EL+K_fic;
      [F_EL]=F_shell(dA_recap,fb,gs,ndof);
    case "BKWA24NS TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24NS(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);

    case "BKWA20" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20(xyz_EL,mat,type_n,gs);

    case "BKWA20N" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20N(xyz_EL,mat,type_n,gs);

    case "BKWA20NS" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20NS(xyz_EL,mat,type_n,gs);

    case "BKWA20S" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20S(xyz_EL,mat,type_n,gs);

      
    case "BKWA24N TZ OLD" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N_OLD(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);

    case "BKWA24N TZ0" % experimental
      scaling.alpha=mat.Db*coef_fic(1);
      scaling.alphabar=mat.Ds*coef_fic(2);
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N(xyz_EL,mat,type_n,gs);
      [Bx_thtz,By_thtz,Bbar_thtz,dA_recap] = B_TZ0(xyz_EL,mat,type_n,gs);

    case "BKWA24N FP TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap,rst] = B_BKWA24N_FP(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);

    case "BKWA24N AVG TZ" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap,rst] = B_BKWA24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);
      
      % CASE USING FODHIL MODIFICATION
    case "BKWA24 TZ F" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);

    case "BKWA24N TZ F" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap,rst] = B_BKWA24N(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);

    case "BKWA24NS TZ F" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24NS(xyz_EL,mat,type_n,gs);
      [B_thtz,~] = B_TZ(xyz_EL,mat,type_n,gs);

    case "BKWA20 F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20(xyz_EL,mat,type_n,gs);

    case "BKWA20N F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20N(xyz_EL,mat,type_n,gs);

    case "BKWA20NS F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20NS(xyz_EL,mat,type_n,gs);

    case "BKWA20S F" % experimental
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA20S(xyz_EL,mat,type_n,gs);
      
    case "BKWA24N TZ T241215" % experimental
      scaling.alpha=coef_fic(1)*mat.Ds;
      scaling.alphabar=coef_fic(2)*mat.Ds;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N_T241215(xyz_EL,mat,type_n)      
      [B_thtz] = B_TZ_241217(xyz_EL);

    case "BKWA24N TZ0 T241215" % experimental
      scaling.alpha=mat.Db*coef_fic(1);
      scaling.alphabar=mat.Ds*coef_fic(2);
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N_T241215(xyz_EL,mat,type_n);
      [Bx_thtz,By_thtz,Bbar_thtz,dA_full] = B_TZ0(xyz_EL,mat,type_n,gs);

    case "BKWA24N TZ AVG T241215" % experimental
      scaling.alpha=coef_fic(1)*mat.Db;
      scaling.alphabar=coef_fic(2)*mat.Db;
      r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
      [B,dA_recap] = B_BKWA24N_AVG_T241215(xyz_EL,mat,type_n,n_avg_EL.');   
      [B_thtz] = B_TZ_241217(xyz_EL);

      
      
  end