function C_sup0_full=compute_c_sup0(t1_full,t2_full,a_tld_sup1,a_tld_sup2)

% loop based version
C_sup0_full=zeros(2,2,4);
for loop=1:4
  C_sup0_full(:,:,loop)=[a_tld_sup1(:,loop) a_tld_sup2(:,loop)].'*[t1_full(:,loop) t2_full(:,loop)];
end