function [Bx_thtz,By_thtz,Bbar_thtz,dA_full] = func_B_fic(x_n,mat,type_n)


% gauss at corner node
gs_corners=[-1 -1; 1 -1; 1 1; -1 1];
[a_tld_sub1,a_tld_sub2,a_tld_sup1,a_tld_sup2,...
          a_full,dA_full]=compute_a(gs_corners,x_n);
[n_corners_full]=compute_n(a_tld_sub1,a_tld_sub2,dA_full);

%% looping for B theta z
% gauss at corner node
r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
[a_tld_sub1,a_tld_sub2,a_tld_sup1,a_tld_sup2,a_full,dA_full]=compute_a(gs,x_n);
[n_full]=compute_n(a_tld_sub1,a_tld_sub2,dA_full);
[t1_full,t2_full]=compute_t(type_n,n_full);
C_sup0_full=compute_c_sup0(t1_full,t2_full,a_tld_sup1,a_tld_sup2);

[Bx_thtz,By_thtz,Bbar_thtz] = compute_B_TZ0(gs,t1_full,t2_full,C_sup0_full,n_corners_full);