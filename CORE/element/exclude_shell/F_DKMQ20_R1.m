function [F]=F_DKMQ20_R1(dA_recap,fb,gs)

N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)

% preallocation
ndof=5;
sz=length(dA_recap);
fn=zeros(ndof,sz);  

for loop=1:size(gs,1)
  dA=dA_recap(loop);
  s=gs(loop,1); t=gs(loop,2);
  
% force node equivalent
  fn=fn+fb*N(s,t)*dA;
  
end

F=fn(:);

end