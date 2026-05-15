function [Bb,Bs]=compute_Bb_Bs_condens(Bbu,Bsu,Bbdlt,Bsdlt,dA,mat);

Kb_dlt=zeros(4,4);
Ks_dlt=zeros(4,4);
Ks_dlt_u=zeros(4,24);
Ks_u_dlt=zeros(24,4);
for loop=1:4
  Kb_dlt=Kb_dlt+Bbdlt(:,:,loop).'*mat.Hb*Bbdlt(:,:,loop)*dA(loop);
  Ks_dlt=Ks_dlt+Bsdlt(:,:,loop).'*mat.Hs*Bsdlt(:,:,loop)*dA(loop);
  Ks_dlt_u=Ks_dlt_u+Bsdlt(:,:,loop).'*mat.Hs*Bsu(:,:,loop)*dA(loop);
end

K_dlt=Kb_dlt+Ks_dlt;
K_dlt_u=Ks_dlt_u;
K_temp=K_dlt\K_dlt_u;

Bb=zeros(3,24,4);
Bs=zeros(2,24,4);
for loop=1:4
  Bb(:,:,loop)=Bbu(:,:,loop)-Bbdlt(:,:,loop)*K_temp;
  Bs(:,:,loop)=Bsu(:,:,loop)-Bsdlt(:,:,loop)*K_temp;
end