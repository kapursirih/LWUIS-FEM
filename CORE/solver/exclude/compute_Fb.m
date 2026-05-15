function Fb=compute_Fb(ndof,EL,node,fb)
% NEWEST UPDATE
% need input of normal average on the node (DKMQ24_AVG)
%
% NOTES/COMMMENT
% This module is calculating as follows:
% generate stiffness (K), body force (F), apply external node force, apply
% boundary condition with prescribed displacement, calculating displacement
% (U), and then calculate reaction (R) and energy (phi). the result F, U, R
% will be in a node style.
%
% VARIABLE
% depend on this variable input :
% type_EL : type of element name ('DSQK','BAK-A','BAK-B')
% ndof    : number of degree of freedom
% EL      : element matrix [IDnode1 IDnode2 IDnode3 ....]
% node    : node matrix [coord_x coordy]
% n_avg   : normal average on node
% BC      : boundary condition on style2 [IDnode, IDdof, presc.displacement]
% Hb      : bending strain - stress relationship matrix
% Hs      : shear strain - stress relationship matrix
% Dmat    : material constitutive matrix [Dm Dmb Db Ds]
% v       : poisson ratio
% kap     : shear correction factor
% fb      : body force matrix [dof1;dof2;...]
% fn      : node force matrix [nodeID dof1 dof2....]
% fd      : distribute force (sinusoidal) - available soon
% rho     : mass matrix

%% stiffness matrix and force matrix due selfweight
Fb=zeros(ndof*size(node,1),1);
for i=1:size(EL,1) %loop for kl assign to Kg (global stiffness matrix)
  ni=EL(i,:);
  index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
  
  [F_EL]=F_shell(dA_recap,fb,gs,ndof);
  
  Fb(index(:))=Fb(index(:))+F_EL; %assign local force Fl into global force Fg
end
