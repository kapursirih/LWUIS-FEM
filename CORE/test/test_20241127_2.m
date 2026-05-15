% %{
clear
clc

kap=5/6
v=0.3
h=1
E=10.92
[mat]=func_mat_isotrop(E,h,v,kap)

alpha=10^-3*mat.Db
x_n=[0 0 0
  10 2 1
  8 8 -1
  4 6 0]
type_n=0;
r=1/sqrt(3)
gs=[-r -r; r -r; r r; -r r];

% gauss at corner node
gs_corners=[-1 -1; 1 -1; 1 1; -1 1];
[a_tld_sub1,a_tld_sub2,a_tld_sup1,a_tld_sup2,...
          a_full,dA_full]=compute_a(gs_corners,x_n);
[n_corners_full]=compute_n(a_tld_sub1,a_tld_sub2,dA_full);

%% looping for B theta z
% gauss at corner node
[a_tld_sub1,a_tld_sub2,a_tld_sup1,a_tld_sup2,a_full,dA_full]=compute_a(gs,x_n);
[n_full]=compute_n(a_tld_sub1,a_tld_sub2,dA_full);
[t1_full,t2_full]=compute_t(type_n,n_full);
C_sup0_full=compute_c_sup0(t1_full,t2_full,a_tld_sup1,a_tld_sup2);

[Bx_thtz,By_thtz,Bbar_thtz] = compute_B_TZ0(gs,t1_full,t2_full,C_sup0_full,n_corners_full);
K_tz=zeros(24,24)
[K1]=K_fic_V0(dA_full,alpha,Bx_thtz)
[K2]=K_fic_V0(dA_full,alpha,By_thtz)
[K3]=K_fic_V0(dA_full,alpha,Bbar_thtz)
K_tz=K1+K2+K3;

fb=[0 0 0 0 0 0].'
sc.alpha=alpha
sc.alphabar=alpha
[Kc1,F] = K_BKWA24_AVG(x_n,n_full,mat,fb,sc)

[Kc2,F] = K_BKWA24_AVG(x_n,n_full,mat,fb,sc)


