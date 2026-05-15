function [K]=shell_K_BKWA_O(mat,dA_recap,B,ndof)

% get material and scaling variable
% v=mat.v; kap=mat.kap; h=mat.h;
Hm=mat.Hm; Hb=mat.Hb; Hs=mat.Hs;
% E=mat.E; Dm=mat.Dm; Db=mat.Db; Ds=mat.Ds;

% preallocation
sz=length(dA_recap);
k0=zeros(ndof*sz); 
Km=k0; 
Ks_u=k0; 
Kb_u=k0;
k00=zeros(sz); 
Kb_dlt=k00; 
Ks_dlt=k00;
k000=zeros(ndof*sz,sz); 
Ks_u_dlt=k000; 
% Kb_u_dlt_s=k000;
Kb_u_dlt=k000;


for loop=1:sz
  
  % get B matrix
  Bm=B.Bm_recap(:,:,loop);
  Bb_u=B.Bb_u_recap(:,:,loop);
%   Bb_us=B.Bb_us_recap(:,:,loop);
  Bb_dlt=B.Bb_dlt_recap(:,:,loop);
  Bs_u=B.Bs_u_recap(:,:,loop);
  Bs_dlt=B.Bs_dlt_recap(:,:,loop);
  
  % get area
  dA=dA_recap(loop);
  
  % compute Km
  Km=Km+Bm.'*Hm*Bm*dA;
  
  % compute Kb_u, Kb_dlt, Kb_u_dlt=0
  Kb_u=Kb_u+Bb_u.'*Hb*Bb_u*dA;
  Kb_dlt=Kb_dlt+Bb_dlt.'*Hb*Bb_dlt*dA;
%   Kb_u_dlt_s=Kb_u_dlt_s+Bb_us.'*Hb*Bb_dlt*dA;
  Kb_u_dlt=Kb_u_dlt+Bb_u.'*Hb*Bb_dlt*dA;
  
  % compute Ks_u, Ks_dlt, Ks_u_dlt
  Ks_u=Ks_u+Bs_u.'*Hs*Bs_u*dA;
  Ks_dlt=Ks_dlt+Bs_dlt.'*Hs*Bs_dlt*dA;
  Ks_u_dlt=Ks_u_dlt+Bs_u.'*Hs*Bs_dlt*dA;
  
end


% compute K_u, K_dlt, K_u_dlt, K_dlt_u
K_u=Kb_u+Ks_u+Km;
K_dlt=Kb_dlt+Ks_dlt;
K_u_dlt=Ks_u_dlt+Kb_u_dlt;
K_dlt_u=K_u_dlt.';

% compute K
K=K_u-K_u_dlt/K_dlt*K_dlt_u;

end