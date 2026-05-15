% %{
clear
clc

kap=5/6
v=0.3
h=0.8
E=28500
[mat]=func_mat_isotrop(E,h,v,kap)

alpha=10^-3*mat.Db
x_n=[-50 -50 10
     50 -50 -10
     50 50 10
    -50 50 -10]
type_n=0;
r=1/sqrt(3)
gs=[-r -r; r -r; r r; -r r];

% normal at corner node
[n_corner_full]=shell_n_corner(x_n)
RN_full=shell_RN(n_corner_full)

% normal at gauss node
[n_full,dA_full,a_tld_sup_full]=shell_n(x_n)
[t1_full,t2_full]=shell_t(type_n,n_full)
C0_full=shell_C0(t1_full,t2_full,a_tld_sup_full)
[tsk,nk,Lk] = shell_tsk_nk_Lk(x_n,n_corner_full)
[A_u,A_gm,A_dlt]=shell_A(tsk,nk,Lk,RN_full)
Bm_full=shell_Bm(t1_full,t2_full,C0_full)
Bbbt_full=shell_Bbbt(t1_full,t2_full,C0_full,RN_full)
Bbrst_full=shell_Bbrst(t1_full,t2_full,n_full,C0_full)
Bbu_full=Bbbt_full+Bbrst_full

Bbdltbt_full=shell_Bbdltbt(t1_full,t2_full,C0_full,tsk)
Bbdlt_full=Bbdltbt_full;
[Bsu_full,Bsdlt_full]=shell_Bsu_Bsdlt(A_gm,A_u,A_dlt,C0_full)
[Bb,Bs]=shell_Bb_Bs_condens(Bbu_full,Bsu_full,Bbdlt_full,Bsdlt_full,dA_full,mat);



