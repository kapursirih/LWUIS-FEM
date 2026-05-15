function [F]=F_shell(dA_recap,fb,ndof)

N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)

% preallocation
r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
sz=length(dA_recap);
fn=zeros(ndof,sz);  

for loop=1:4
  dA=dA_recap(loop);
  s=gs(loop,1); t=gs(loop,2);
  
% force node equivalent
  fn=fn+fb*N(s,t)*dA;
  
end

F=fn(:);

end