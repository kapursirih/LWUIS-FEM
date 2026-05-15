function [M_nod,T_nod]=modulepost1(type_EL,ndof,EL,node,u,Hmat,Dmat,v,h)
% module to generate Moment, and shear
% depend on variable input:
% type_EL : type of element name ('DSQK','BAK-A','BAK-B')
% ndof    : number of degree of freedom
% EL      : element matrix [IDnode1 IDnode2 IDnode3 ....]
% node    : node matrix [coord_x coordy]
% u       : displacement on dof style [dof1 dof2 dof3 ...]
% Hb      : bending strain - stress relationship matrix
% Hs      : shear strain - stress relationship matrix
% Dmat    : material constitutive matrix [Dm Dmb Db Ds]
% v       : poisson ratio

% stress
M_nod=zeros(size(node,1),3);
T_nod=zeros(size(node,1),2);
M_EL=zeros([size(EL),3]);
T_EL=zeros([size(EL),2]);
num_nod=zeros(size(node,1),1);
for i=1:size(EL,1) %loop for sg assign to Sg (stress element matrix)
  ni=EL(i,:);
  index=ndof*(ni-1)+(1:ndof).'*ones(1,size(ni,2));
  xy_EL=node(ni,:); %get coordinate [x,y] list on selected element
  u_EL=u(index(:));
  for j=1:size(ni,2) %loop for all node on selected element
    xy_node=node(EL(i,j),:); %get  coordinate x on node target
    switch type_EL
      case 'MITC4'
        [M_nod1,T_nod1]=M_MITC4(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'DSQ'
        [M_nod1,T_nod1]=M_DSQ(xy_EL,xy_node,u_EL,Hmat,Dmat,v);
      case 'DSQK'
        [M_nod1,T_nod1]=M_DSQK(xy_EL,xy_node,u_EL,Hmat,Dmat,v);
      case 'BWQ'
        [M_nod1,T_nod1]=M_BWQ(xy_EL,xy_node,u_EL,Hmat,Dmat,v,h);
      case 'BAK-A'
        [M_nod1,T_nod1]=M_BAKA(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'BAK-B'
        [M_nod1,T_nod1]=M_BAKB(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'Q4Gms'
        [M_nod1,T_nod1]=M_Q4Gms(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'Q4Gms+'
        [M_nod1,T_nod1]=M_Q4Gmsp(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'DKMQ'
        [M_nod1,T_nod1]=M_DKMQ(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'DKMQ-KL'
        [M_nod1,T_nod1]=M_DKMQ_KL(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'DKMT-KL'
        [M_nod1,T_nod1]=M_DKMT_KL(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'DKMT-FF'
        [M_nod1,T_nod1]=M_DKMT_FF(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'T3gm_s'
        [M_nod1,T_nod1]=M_T3gm_s(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'T3gm_r'
        [M_nod1,T_nod1]=M_T3gm_r(xy_EL,xy_node,u_EL,Hmat,Dmat);
      case 'MITC3'
        [M_nod1,T_nod1]=M_MITC3(xy_EL,xy_node,u_EL,Hmat);
      case 'MITC3+'
        [M_nod1,T_nod1]=M_MITC3_plus(xy_EL,xy_node,u_EL,Hmat);
      case 'DST'
        [M_nod1,T_nod1]=M_DST(xy_EL,xy_node,u_EL,Hmat,Dmat,v);
      case 'DSTK'
        [M_nod1,T_nod1]=M_DSTK(xy_EL,xy_node,u_EL,Hmat,Dmat,v);
      case 'DKMT'
        [M_nod1,T_nod1]=M_DKMT(xy_EL,xy_node,u_EL,Hmat,Dmat);
    end
    M_nod(EL(i,j),:)=M_nod(EL(i,j),:)+M_nod1.';
    T_nod(EL(i,j),:)=T_nod(EL(i,j),:)+T_nod1.';
    M_EL(i,j,:)=reshape(M_nod1,1,1,[]);
    T_EL(i,j,:)=reshape(T_nod1,1,1,[]);
    num_nod(EL(i,j),:)=num_nod(EL(i,j),:)+1;
  end
end
M_nod=M_nod./num_nod;
T_nod=T_nod./num_nod;

end

