function [Fn]=compute_Fn(ndof,node,fn)

%% apply external force (node load)
Fn=zeros(ndof*size(node,1),1);
for i=1:size(fn,1) %loop for Node force
  ni=fn(i,1);
  index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
  f=fn(i,2:end).'; %define local force for current NF
  Fn(index)=Fn(index)+f; %assign local force Fl into global force Fg
end
