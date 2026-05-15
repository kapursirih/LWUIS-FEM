% %{
clear
clc

kap=5/6
v=0.3
h=0.8
E=28500
[mat]=func_mat_isotrop(E,h,v,kap)

alpha=10^-3*mat.Db
xn=[-50 -50 10
     50 -50 -10
     50 50 10
    -50 50 -10]
type_n=0;
r=1/sqrt(3)
gs=[-r -r; r -r; r r; -r r];

% normal at corner node
gs_corners=[-1 -1; 1 -1; 1 1; -1 1];
[a_tld_sub1,a_tld_sub2,a_tld_sup1,a_tld_sup2,...
          a_full,dA_full]=compute_a(gs_corners,xn);
[n_corners_full]=compute_n(a_tld_sub1,a_tld_sub2,dA_full);
RN=compute_shell_RN(n_corners_full);


% normal at gauss node
[a_tld_sub1,a_tld_sub2,a_tld_sup1,a_tld_sup2,a_full,dA_full]=compute_a(gs,xn);
[n_full]=compute_n(a_tld_sub1,a_tld_sub2,dA_full);
[t1_full,t2_full]=compute_t(type_n,n_full);
C_sup0_full=compute_c_sup0(t1_full,t2_full,a_tld_sup1,a_tld_sup2);
[tsk,Lk]=compute_tsk(xn);
nk=compute_nk(n_corners_full);

[Bm,Bbu,Bbdlt]=compute_Bbu(gs,RN,t1_full,t2_full,n_corners_full,C_sup0_full,tsk);
[Bsu,Bsdlt]=compute_Bsu(gs,RN,t1_full,t2_full,n_corners_full,C_sup0_full,tsk,nk,Lk);
[Bb,Bs]=compute_Bb_Bs_condens(Bbu,Bsu,Bbdlt,Bsdlt,dA_full,mat);

%% looping for B theta z

[Bx_thtz,By_thtz,Bbar_thtz] = compute_B_TZ0(gs,t1_full,t2_full,C_sup0_full,n_corners_full);
K_tz=zeros(24,24);
[K1]=K_fic_V0(dA_full,alpha,Bx_thtz);
[K2]=K_fic_V0(dA_full,alpha,By_thtz);
[K3]=K_fic_V0(dA_full,alpha,Bbar_thtz);
% [Kt]=K_fic_V0(dA_full,alpha,Bbar_thtz+Bx_thtz+By_thtz)

K_tz=K1+K2+K3;



