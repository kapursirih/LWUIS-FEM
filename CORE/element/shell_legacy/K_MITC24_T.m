function [K]=K_MITC24_T(mat,dA_recap,alpha,B)
% only use a new fictitious 

% get material and scaling variable
% v=mat.v; kap=mat.kap; h=mat.h; 
Hm=mat.Hm; Hb=mat.Hb; Hs=mat.Hs; 
% E=mat.E; Dm=mat.Dm; Db=mat.Db; Ds=mat.Ds;

Bm_recap=B.Bm_recap;
Bb_recap=B.Bb_recap;
Bs_recap=B.Bs_recap;
B_thtz_recap=B.B_thtz_recap;

% preallocation
ndof=6;
sz=length(dA_recap);
k0=zeros(ndof*sz); 
Km=k0; Kb=k0; Ks=k0; 
Kthtz=k0;

%looping for stiffness and force
for loop=1:sz
  
  % get Bm Bb Bs
Bm=Bm_recap(:,:,loop);
Bb=Bb_recap(:,:,loop);
Bs=Bs_recap(:,:,loop);
Bthtz=B_thtz_recap(:,:,loop);
dA=dA_recap(loop);

% stiffness
  Km=Km+Bm.'*Hm*Bm*dA;
  Kb=Kb+Bb.'*Hb*Bb*dA;
  Ks=Ks+Bs.'*Hs*Bs*dA; % Bs (eq.70)
  Kthtz=Kthtz+alpha*(Bthtz.'*Bthtz)*dA;

end

K=Km+Kb+Ks+Kthtz;

end