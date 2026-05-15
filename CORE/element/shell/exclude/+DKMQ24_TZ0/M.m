function [N,M,T]=M(xyz_EL,mat,type_n,u_EL)

% shell strain
[B,~] = func_B(xyz_EL,mat,type_n);

Hm=mat.Hm; Hb=mat.Hb; Hs=mat.Hs; 

sz=zeros(4,3);
N=sz; M=sz;
sz=zeros(4,2);
T=sz;
for loop=1:4
Bm=B.Bm_recap(:,:,loop);
Bb=B.Bb_recap(:,:,loop);
Bs=B.Bs_recap(:,:,loop);  
N(loop,:)=(Hm*Bm*u_EL);
M(loop,:)=(Hb*Bb*u_EL);
T(loop,:)=(Hs*Bs*u_EL);
end