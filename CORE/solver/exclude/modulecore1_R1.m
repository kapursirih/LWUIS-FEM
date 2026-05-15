function [K,F_node,u_node,phi,R_node]=modulecore1_R1(type_EL,ndof,EL,node,BC,mat,fb,fn,scaling)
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

% stiffness matrix and force matrix due selfweight
% sz=zeros(sum((sum(EL~=0,2)*ndof).^2,1),1);
sz=zeros(size(EL,1)*(size(EL,2)*ndof)^2,1); % size of sparse input matrix
Krow=sz; Kcol=sz; Kval=sz; id_K=0; % make sparse input matrix and start ID from zero
F1=zeros(ndof*size(node,1),1);
for i=1:size(EL,1) %loop for kl assign to Kg (global stiffness matrix)
  ni=EL(i,:);
  index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
  idcol_K=repmat(index(:).',numel(index.'),1); %column map for stiffness sparse
  idrow_K=repmat(index(:),1,numel(index)); % row map for stiffness sparse
  xyz_EL=node(ni,1:3); %get coordinate [x,y,z] list on selected element
  switch type_EL
    case 'DKMQ24'
      [K_EL,F_EL]=K_DKMQ24(xyz_EL,mat,fb,scaling);
    case 'DKMQ24 v2'
      [K_EL,F_EL]=K_DKMQ24_v2(xyz_EL,mat,fb,scaling);
          case 'BKWA24'
      [K_EL,F_EL]=K_BKWA24(xyz_EL,mat,fb,scaling);
                case 'BKWA24 v2'
      [K_EL,F_EL]=K_BKWA24_v2(xyz_EL,mat,fb,scaling);
                      case 'BKWA24 v3'
      [K_EL,F_EL]=K_BKWA24_v3(xyz_EL,mat,fb,scaling);
                            case 'BKWA24 v4'
      [K_EL,F_EL]=K_BKWA24_v4(xyz_EL,mat,fb,scaling);
                                  case 'BKWA24 v5'
      [K_EL,F_EL]=K_BKWA24_v5(xyz_EL,mat,fb,scaling);
  end
  id_K=id_K(end)+(1:numel(idcol_K));
  Krow(id_K)=idrow_K(:);
  Kcol(id_K)=idcol_K(:);
  Kval(id_K)=K_EL(:);
  F1(index(:))=F1(index(:))+F_EL; %assign local force Fl into global force Fg
end
K=sparse(Krow,Kcol,Kval,ndof*size(node,1).',ndof*size(node,1).');

% apply external force (node load)
F2=zeros(ndof*size(node,1),1);
for i=1:size(fn,1) %loop for Node force
  ni=fn(i,1);
  index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
  f=fn(i,2:end).'; %define local force for current NF
  F2(index)=F2(index)+f; %assign local force Fl into global force Fg
end
F=F1+F2;

% apply boundary condition and prescribed displacement
u=zeros(size(K,1),1); % zero matrix of u
fixdof=zeros(size(BC,1),1); % zero matrix of fixdof
for i=1:size(BC,1)
  ni=BC(i,1);% nodal boundary condition
  nn1=BC(i,2); % dof boundary condition
  index=(ndof*(ni-1))+nn1; % get the index of dof
  u(index)=BC(i,3); % apply dof value on matrix u
  fixdof(i)=index; % store number dof on matrix fixdof
end
F=F-K*u; % apply prescribed displacement as force

% calculate displacement
alldof=1:size(K,1); % all number of dof, depended by stiffness K size
freedof=setdiff(alldof,fixdof); % set difference to seek a freedof
Kr=K(freedof,freedof); Fr=F(freedof); % reduction of K and F
% check=condest(Kr);
ur=Kr\Fr; % calculate reducted u from reduction of K and F
u(freedof)=ur; % assign reducted u to u global

% post calculation
phi=u.'*K*u; % calculate energy

R=zeros(size(K,1),1);% zero matrix of Reaction, depended by stiffness K size
R(fixdof)=K(fixdof,alldof)*u(alldof)-F(fixdof); % calc. reaction (onnate)
% R1=K(freedof,fixdof).'*u(freedof); % irwan katili
% R2=K(fixdof,alldof)*u(alldof)-F(fixdof); % onnate

%reshape result based on node
u_node=reshape(u,ndof,[]).'; % displacement in node style
F_node=reshape(F,ndof,[]).'; % force in node style
R_node=reshape(R,ndof,[]).'; % reaction in node style


end