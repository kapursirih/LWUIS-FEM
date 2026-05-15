function C0_full=shell_C0(t1_full,t2_full,a_tld_sup_full)
% loop based version
C0_full=zeros(2,2,4);
for loop=1:4
  t1=t1_full(:,loop);
  t2=t2_full(:,loop);
  a_tld_sup=a_tld_sup_full(:,:,loop);
  
  C0=[a_tld_sup.'*[t1 t2]];
  C0_full(:,:,loop)=C0;
end
end