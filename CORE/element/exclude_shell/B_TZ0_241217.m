
function [Bxtz_full,Bytz_full,Bbar_tz] = B_TZ0_241217(x_n,type_n)

[n_corners_full,~,~]=shell_n_corner(x_n);

[n_full,~,a_tld_sup_full] = shell_n(x_n); % normal vector at gauss node, area part, a_tilde_superscript
[t1_full,t2_full]=shell_t(type_n,n_full);
C0_full=shell_C0(t1_full,t2_full,a_tld_sup_full);
[Bxtz_full,Bytz_full,Bbar_tz] = shell_Btz0(t1_full,t2_full,C0_full,n_corners_full);

end