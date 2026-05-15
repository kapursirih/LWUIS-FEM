function [K,F,W,u,phi,V,d]=modulecore2(type_EL,ndof,EL,node,BC,Hmat,Dmat,v,h,kap,fb,fn,rho,mode)

% This module generate stiffness (K), force (F) and displacement (u), and energy (phi), 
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
sz=zeros(size(EL,1)*(size(EL,2)*ndof)^2,1);
Krow=sz; Kcol=sz; Kval=sz; id=0;
F1=zeros(ndof*size(node,1),1);
for i=1:size(EL,1) %loop for kl assign to Kg (global stiffness matrix)
    ni=EL(i,:);
    index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
    idcol=repmat(index(:).',numel(index.'),1); %column map for stiffness sparse
    idrow=repmat(index(:),1,numel(index)); % row map for stiffness sparse
    x_EL=node(ni,1); %get coordinate [x,y] list on selected element
    y_EL=node(ni,2); %get coordinate [x,y] list on selected element
    switch type_EL
      case 'MITC4'
        [K_EL,F_EL]=K_MITC4(x_EL,y_EL,Hmat,fb);
      case 'BAK-A'
        [K_EL,F_EL]=K_BAKA(x_EL,y_EL,Hmat,fb);
      case 'BAK-B'
        [K_EL,F_EL]=K_BAKB(x_EL,y_EL,Hmat,fb);
      case 'BWQ'
        [K_EL,F_EL]=K_BWQ(x_EL,y_EL,Hmat,fb,v,h);
      case 'Q4Gms'
        [K_EL,F_EL]=K_Q4Gms(x_EL,y_EL,Hmat,fb);
      case 'Q4Gms+'
        [K_EL,F_EL]=K_Q4Gmsp(x_EL,y_EL,Hmat,Dmat,fb);
      case 'DSQ'
        [K_EL,F_EL]=K_DSQ(x_EL,y_EL,Hmat,Dmat,v,fb);        
      case 'DSQK'
        [K_EL,F_EL]=K_DSQK(x_EL,y_EL,Hmat,Dmat,v,fb);
      case 'DKMQ'
        [K_EL,F_EL]=K_DKMQ(x_EL,y_EL,Hmat,Dmat,fb);
      case 'DKMQ-KL'
        [K_EL,F_EL]=K_DKMQ_KL(x_EL,y_EL,Hmat,Dmat,fb);
      case 'DKMT-KL'
        [K_EL,F_EL]=K_DKMT_KL(x_EL,y_EL,Hmat,Dmat,fb);
      case 'DKMT-FF'
        [K_EL,F_EL]=K_DKMT_FF(x_EL,y_EL,Hmat,Dmat,fb);
      case 'T3gm_s'
        [K_EL,F_EL]=K_T3gm_s(x_EL,y_EL,Hmat,Dmat,fb);
      case 'T3gm_r'
        [K_EL,F_EL]=K_T3gm_r(x_EL,y_EL,Hmat,Dmat,fb);
      case 'MITC3'  
        [K_EL,F_EL]=K_MITC3(x_EL,y_EL,Hmat,fb);
      case 'MITC3+'  
        [K_EL,F_EL]=K_MITC3_plus(x_EL,y_EL,Hmat,fb);
      case 'DST'
        [K_EL,F_EL]=K_DST(x_EL,y_EL,Hmat,Dmat,v,fb);
      case 'DSTK'
        [K_EL,F_EL]=K_DSTK(x_EL,y_EL,Hmat,Dmat,v,fb);
      case 'DKMT'
        [K_EL,F_EL]=K_DKMT(x_EL,y_EL,Hmat,Dmat,v,fb);
    end
    switch type_EL
      case {'DKMT','DSTK','DST','MITC3+','MITC3','T3gm_r','T3gm_s','DKMT-FF','DKMT-KL'}
        [W_EL]=W_3node(x_EL,y_EL,rho,h);
        otherwise
            [W_EL]=W_4node(x_EL,y_EL,rho,h);
      end
    
    id=id(end)+(1:numel(idcol));
    
    Krow(id)=idrow(:);
    Kcol(id)=idcol(:);
    Kval(id)=K_EL(:);
    
    Wrow(id)=idrow(:);
    Wcol(id)=idcol(:);
    Wval(id)=W_EL(:);
    
    F1(index(:))=F1(index(:))+F_EL; %assign local force Fl into global force Fg
end
K=sparse(Krow,Kcol,Kval,ndof*size(node,1).',ndof*size(node,1).');
W=sparse(Wrow,Wcol,Wval,ndof*size(node,1).',ndof*size(node,1).');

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
u=zeros(size(K,1),1);
fixdof=zeros(size(BC,1),1);
for i=1:size(BC,1)
    ni=BC(i,1);% nodal boundary condition
    nn1=BC(i,2); % dof boundary condition
    index=(ndof*(ni-1))+nn1;
    u(index)=BC(i,3); % besar nilai u pada index tsb
    fixdof(i)=index;
end
F=F-K*u;

% matrix reduction
alldof=1:size(K,1);
freedof=setdiff(alldof,fixdof);
Kr=K(freedof,freedof); Fr=F(freedof); Wr=W(freedof,freedof);

% calculate displacement
ur=Kr\Fr;
u(freedof)=ur;

% calculate energy
phi=u.'*K*u;

%free vibration
V=zeros(ndof*size(node,1),mode); % %preallocation matriks vek
[Vr,D]=eigs(Kr,Wr,mode,'sm'); %eigen (V as Vector, D as Value)
V(freedof,:)=Vr; % inisiasi hasil eigen vektor sesuai id_reduksi
d=sqrt(diag(D)); %frekuensi sesuai mode input
end
                                            