function [K]=K_fic_V0(dA_recap,alpha,B_thtz_recap)

% get material and scaling variable
% v=mat.v; kap=mat.kap; h=mat.h;
% E=mat.E; Dm=mat.Dm;  Ds=mat.Ds;

% preallocation
ndof=6;
sz=length(dA_recap);
k0=zeros(ndof*sz);
Kthtz=k0;

%looping for stiffness and force
for loop=1:sz
  B_thtz=B_thtz_recap(:,:,loop);
  dA=dA_recap(loop);
  
  % stiffness
  Kthtz=Kthtz+alpha*(B_thtz.'*B_thtz)*dA;
end

K=Kthtz;

end