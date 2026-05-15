function [u,R]=compute_u_R(ndof,BC,K,F)

%% apply boundary condition and prescribed displacement
fixdof=zeros(size(BC,1),1); % zero matrix of fixdof
for i=1:size(BC,1)
  ni=BC(i,1);% nodal boundary condition
  nn1=BC(i,2); % dof boundary condition
  index=(ndof*(ni-1))+nn1; % get the index of dof
  fixdof(i)=index; % store number dof on matrix fixdof
end

%% calculate displacement
alldof=1:size(K,1); % all number of dof, depended by stiffness K size
freedof=setdiff(alldof,fixdof); % set difference to seek a freedof
Kr=K(freedof,freedof); 
Fr=F(freedof); % reduction of K and F
% check=condest(Kr);
ur=Kr\Fr; % calculate reducted u from reduction of K and F
u(freedof)=ur; % assign reducted u to u global

%% calculate reaction
R=zeros(size(K,1),1);% zero matrix of Reaction, depended by stiffness K size
R(fixdof)=K(fixdof,alldof)*u(alldof)-F(fixdof); % calc. reaction (onnate)
% R1=K(freedof,fixdof).'*u(freedof); % irwan katili
% R2=K(fixdof,alldof)*u(alldof)-F(fixdof); % onnate
