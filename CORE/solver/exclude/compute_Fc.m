
function [Fc]=compute_Fc(ndof,BC,K)


%% apply boundary condition and prescribed displacement
u=zeros(size(K,1),1); % zero matrix of u
for i=1:size(BC,1)
  ni=BC(i,1);% nodal boundary condition
  nn1=BC(i,2); % dof boundary condition
  index=(ndof*(ni-1))+nn1; % get the index of dof
  u(index)=BC(i,3); % apply dof value on matrix u
end
Fc=-K*u; % apply prescribed displacement as force
