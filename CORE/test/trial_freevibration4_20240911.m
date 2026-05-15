close all
clear
clc

a=-12;
b=3;
h_=[0.01 2]
type_EL_={"BKWA24N TZ T241215" };


coef_fic1_=[10^-7 10^-8 10^-9];
coef_fic2_=[10^-7 10^-8 10^-9];


node_ID_={'square coplanar' 'quadrilateral coplanar' ...
  'square non-coplanar' 'quadrilateral non coplanar'}
node_{1}=[ 0 0 0
  10 0 0
  10 10 0
  0 10 0];
node_{2}=[ 3 3 0
  12,0,0
  9 6 0
  6 10 0];
node_{3}=[ 0 0 0
  10 0 1
  10 10 -1
  0 10 0];
node_{4}=[ 3 3 0
  12,0,1
  9 6 -1
  6 10 0];

trisurf([1 2 3 4],node_{2}(:,1),node_{2}(:,2),node_{2}(:,3))

loop=0;
    for j=1:length(coef_fic2_)
          for k=1:length(h_)
for m=1:length(node_)
      for l=1:length(type_EL_)
        loop=loop+1;
        coef_fic(loop,:)=[coef_fic1_(j),coef_fic2_(j)];
        h(loop,:)=h_(k);
        type_EL{loop,:}=type_EL_{l};
        node{loop,:}=node_{m}; node_ID{loop,:}=node_ID_{m};
        eigval=freevib(coef_fic(loop,:),h(loop,:),type_EL{loop,:},node{loop,:});
        result(loop,:)=eigval;
      end
    end
  end
end

ID=[1:loop].';
result_=table(ID,node_ID,coef_fic,h,type_EL,result)

function lm=freevib(coef_fic,h,type_EL,node)

% element
ndof=6;
% type_EL='DKMQ24 AVG2';

%material
E=2.1*10^5;
v=0.3;
kap=5/6;
% h=1;
[mat]=func_mat_isotrop(E,h,v,kap);

%structure
% node=[ 0 0 0
%   10 0 0
%   10 10 0
%   0 10 0];
EL=[1 2 3 4];
[n_avg,num_nod]=func_avg_norm(EL,node);

%load
fb=[0;0;0;0;0;0];

% boundary condition
BC=[1 1 0 0 0 0 0 0];


% free vibration properties
type_n=0;

% stiffness
% [K,lm]=modulecore2_R3(type_EL,ndof,EL,node,n_avg,BC,mat,scaling,mode,type_n);
K=compute_K(type_EL,ndof,EL,node,n_avg,mat,coef_fic,type_n);
lm=compute_lm0(K);

%% reshape result based on node style
% u_node=reshape(u,ndof,[]).'; % displacement in node style
% F_node=reshape(F,ndof,[]).'; % force in node style
% R_node=reshape(R,ndof,[]).'; % reaction in node style

end
