
function [K_EL,F_EL]=K_F(xyz_EL,mat,fb,coef_fic,type_n)


% shell strain
[B,dA_EL] = func_B(xyz_EL,mat,type_n);

% strain for fictitious stiffness
[Bx_thtz,By_thtz,Bbar_thtz,~] = func_B_fic(xyz_EL,mat,type_n);

% shell stiffness(membrane, bending)
[K_EL]=func_K(mat,dA_EL,B);

% fictitious coefficient (alpha and alphabar)
alpha=coef_fic(1)*mat.Db;
alphabar=coef_fic(2)*mat.Ds;

% fictitious stiffness
[K_tzx]=func_K_fic(dA_EL,alpha,Bx_thtz);
[K_tzy]=func_K_fic(dA_EL,alpha,By_thtz);
[K_tzbar]=func_K_fic(dA_EL,alphabar,Bbar_thtz);
K_fic=K_tzx+K_tzy+K_tzbar;

% total stiffness
[K_EL]=K_EL+K_fic;

% force
[F_EL]=func_F(dA_EL,fb);
end