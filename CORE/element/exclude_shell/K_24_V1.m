function [K]=K_24_V1(mat,dA_recap,alpha,B)

% get material and scaling variable
% v=mat.v; kap=mat.kap; h=mat.h;
Hm=mat.Hm; Hb=mat.Hb; Hs=mat.Hs;
% E=mat.E; Dm=mat.Dm; Db=mat.Db; Ds=mat.Ds;

Bm_recap=B.Bm_recap;
Bb_u_recap=B.Bb_u_recap;
Bb_dlt_recap=B.Bb_dlt_recap;
Bs_u_recap=B.Bs_u_recap;
Bs_dlt_recap=B.Bs_dlt_recap;
B_thtz_recap=B.B_thtz_recap;

% preallocation
ndof=6;
sz=length(dA_recap);
k0=zeros(ndof*sz); Km=k0; Ks_u=k0; Kb_u=k0;
Kthtz=k0; Kbarthtz=k0;
k00=zeros(sz); Kb_dlt=k00; Ks_dlt=k00;
k000=zeros(ndof*sz,sz); Ks_u_dlt=k000;

% Kthtz=k0; Kbarthtz=k0;

%looping for stiffness and force
for loop=1:sz
  
  % get Bm Bb Bs
  Bm=Bm_recap(:,:,loop);
  Bb_u=Bb_u_recap(:,:,loop);
  Bb_dlt=Bb_dlt_recap(:,:,loop);
  Bs_u=Bs_u_recap(:,:,loop);
  Bs_dlt=Bs_dlt_recap(:,:,loop);
  
  Bthtz=B_thtz_recap(:,:,loop);

  dA=dA_recap(loop);
  
  Km=Km+Bm.'*Hm*Bm*dA;
  Kb_u=Kb_u+Bb_u.'*Hb*Bb_u*dA;
  Kb_dlt=Kb_dlt+Bb_dlt.'*Hb*Bb_dlt*dA;
  
  Ks_u=Ks_u+Bs_u.'*Hs*Bs_u*dA;
  Ks_dlt=Ks_dlt+Bs_dlt.'*Hs*Bs_dlt*dA;
  Ks_u_dlt=Ks_u_dlt+Bs_u.'*Hs*Bs_dlt*dA;
  
  Kthtz=Kthtz+alpha*(Bthtz.'*Bthtz)*dA;
end

K_u=Kb_u+Ks_u;
K_dlt=Kb_dlt+Ks_dlt;
K_u_dlt=Ks_u_dlt;
K_dlt_u=K_u_dlt.';

K=K_u-K_u_dlt/K_dlt*K_dlt_u+Km+Kthtz;

end