function [K]=K_thtz(mat,dA_recap,scaling,B)

% get material and scaling variable
% v=mat.v; kap=mat.kap; h=mat.h; 
Hm=mat.Hm; Hb=mat.Hb; Hs=mat.Hs; Dm=mat.Dm;
% E=mat.E; Dm=mat.Dm; Db=mat.Db; Ds=mat.Ds;
alpha=scaling.alpha; alphabar=scaling.alphabar;
B_thtz_recap=B.B_thtz_recap;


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
  Kthtz=Kthtz+alpha*Dm*(B_thtz.'*B_thtz)*dA;
end

K=Kthtz;

end