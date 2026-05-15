function [K]=func_K_fic(dA_recap,coef_fic,B_thtz_recap)

% preallocation
Kthtz=zeros(24);

%looping for stiffness and force
for loop=1:4
  % strain for fictitious stiffness
  B_thtz=B_thtz_recap(:,:,loop); 
  % part of area
  dA=dA_recap(loop); 
  % fictitious stiffness
  Kthtz=Kthtz+coef_fic*(B_thtz.'*B_thtz)*dA;   
end

K=Kthtz;

end