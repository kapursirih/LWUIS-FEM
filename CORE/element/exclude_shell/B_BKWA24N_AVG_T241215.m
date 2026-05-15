%{
clear
clc

kap=5/6
v=0.3
h=1
E=10.92
[mat]=func_mat_isotrop(E,h,v,kap)

alpha=10^-3*mat.Db
x_n=[0 0 0
  10 2 5
  8 8 -5
  1 6 0]
type_n=0;
r=1/sqrt(3)
gs=[-r -r; r -r; r r; -r r];
[B,dA_recap] = trial(x_n,mat,type_n,gs)

%}
function [B,dA_full] = B_BKWA24N_AVG_T241215(x_n,mat,type_n,n_avg_full)
% Update:
% matriks B calculation are in separate script file
%
% Reference
% [1] 1Irwan Katili, Jean-Lousi Batoz, Imam Jauhari Maknun, Aziz Hamdouni (2015) the development of DKMQ plate bending element for thick to thin shell analysis based on Naghdi/Reissner/Mindlin Shell theory
% [2] Wawan Chendrawan (1996) (Thesis) formulasi dan evaluasi dinamik getaran beban elemen cangkang discrete kirchhoff mindlin quadrilateral 24 DOF (DKMQ24)
% notasi _ : underscript __: upperscript

% get material and scaling variable
% v=mat.v; kap=mat.kap; h=mat.h;
Hm=mat.Hm; Hb=mat.Hb; Hs=mat.Hs;
% E=mat.E; Dm=mat.Dm; Db=mat.Db; Ds=mat.Ds;
% alpha=scaling.alpha; alphabar=scaling.alphabar;

% normal at corner node
[n_corner_full]=shell_n_corner(x_n);
RN_full=shell_RN(n_avg_full);

% normal at gauss node
[n_full,dA_full,a_tld_sup_full] = shell_n(x_n);
[t1_full,t2_full] = shell_t(type_n,n_full);
C0_full = shell_C0(t1_full,t2_full,a_tld_sup_full);
[tsk,nk,Lk] = shell_tsk_nk_Lk(x_n,n_avg_full);
[A_u,A_gm,A_dlt] = shell_A(tsk,nk,Lk,RN_full);
Bm_full = shell_Bm(t1_full,t2_full,C0_full);
Bbbt_full = shell_Bbbt(t1_full,t2_full,C0_full,RN_full);
Bbrst_full = shell_Bbrst(t1_full,t2_full,n_avg_full,C0_full);
Bbu_full = Bbbt_full+Bbrst_full;

Bbdltbt_full = shell_Bbdltbt(t1_full,t2_full,C0_full,tsk);
Bbdlt_full = Bbdltbt_full;
[Bsu_full,Bsdlt_full] = shell_Bsu_Bsdlt(A_gm,A_u,A_dlt,C0_full);
[Bb_full,Bs_full] = shell_Bb_Bs_condens(Bbu_full,Bsu_full,Bbdlt_full,Bsdlt_full,dA_full,mat);



B.Bm_recap=Bm_full;
B.Bb_u_recap=Bbu_full;
B.Bb_dlt_recap=Bbdlt_full;
B.Bs_u_recap=Bsu_full;
B.Bs_dlt_recap=Bsdlt_full;
B.Bb_recap=Bb_full;
B.Bs_recap=Bs_full;

