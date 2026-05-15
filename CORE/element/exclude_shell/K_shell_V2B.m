function [K]=K_shell_V2B(mat,dA_recap,B,ndof)
% USE FODHIL WAY

% get material and scaling variable
% v=mat.v; kap=mat.kap; h=mat.h;
Hm=mat.Hm; Hb=mat.Hb; Hs=mat.Hs;
% E=mat.E; Dm=mat.Dm; Db=mat.Db; Ds=mat.Ds;

% preallocation
sz=length(dA_recap);
k0=zeros(ndof*sz); 
Km=k0; 
% Ks_u=k0; 
% Kb_u=k0; 
Kb=k0; 
Ks=k0;
k00=zeros(sz); 
Kb_dlt=k00; 
Ks_dlt=k00;
k000=zeros(ndof*sz,sz); 
Ks_u_dlt=k000; 
Kb_u_dlt=k000;

for loop=1:sz
  
  % get Bb_dlt, BB_us, Bs_u, Bs_dlt
  Bb_dlt=B.Bb_dlt_recap(:,:,loop);
  Bb_us=B.Bb_us_recap(:,:,loop);
  Bs_u=B.Bs_u_recap(:,:,loop);
  Bs_dlt=B.Bs_dlt_recap(:,:,loop);
  
  % get dA
  dA=dA_recap(loop);

  % compute Kb_dlt, Ks_dlt, Ks_u_dlt Kb_dlt
  Kb_dlt=Kb_dlt+Bb_dlt.'*Hb*Bb_dlt*dA;
  Ks_dlt=Ks_dlt+Bs_dlt.'*Hs*Bs_dlt*dA;
  Kb_u_dlt=Kb_u_dlt+Bb_us.'*Hb*Bb_dlt*dA;  
  Ks_u_dlt=Ks_u_dlt+Bs_u.'*Hs*Bs_dlt*dA;
  
end

% compute K_dlt, K_u_dlt, and calculate K_dlt\K_dlt_u
K_dlt=Kb_dlt+Ks_dlt;
K_u_dlt=Ks_u_dlt+Kb_u_dlt;
K_dlt_u=K_u_dlt.';
K_temp=K_dlt\K_dlt_u;

%looping for stiffnes
for loop=1:sz
  
  % get Bm Bb_u Bb_dlt Bs_u Bs_dlt
  Bm=B.Bm_recap(:,:,loop);
  Bb_u=B.Bb_u_recap(:,:,loop);
  Bb_dlt=B.Bb_dlt_recap(:,:,loop);
  Bs_u=B.Bs_u_recap(:,:,loop);
  Bs_dlt=B.Bs_dlt_recap(:,:,loop);
  
  % compute Bb Bs
  Bb=Bb_u-Bb_dlt*K_temp;
  Bs=Bs_u-Bs_dlt*K_temp;
  
  % get dA
  dA=dA_recap(loop);
  
  % compute Km Kb Ks
  Km=Km+Bm.'*Hm*Bm*dA;  
  Kb=Kb+Bb.'*Hb*Bb*dA;
  Ks=Ks+Bs.'*Hs*Bs*dA; % Bs (eq.70)
  
end

% compute K
K=Km+Kb+Ks;

end