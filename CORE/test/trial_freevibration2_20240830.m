close all
clear
clc

a=-12;
b=3;
h_=[0.01 2]
type_EL_={'thtz2'};

range=logspace(a,b,b-a+1);
fic1_=range;
fic2_=range;
fic1_=[10^-6];
fic2_=[10^-6];


node_ID_={'square' 'quadrilateral'}
node_{1}=[ 0 0 0
    10 0 0
    10 10 0
    0 10 0];
node_{2}=[ 3 3 0
    12,0,0
    9 6 0
    6 10 0];
  
  trisurf([1 2 3 4],node_{2}(:,1),node_{2}(:,2),node_{2}(:,3))

loop=0;
for m=1:length(node_)
    for l=1:length(type_EL_)
        for k=1:length(h_)
            for j=1:length(fic2_)
                for i=1:length(fic1_)
                    loop=loop+1;
                    fic(loop,:)=[fic1_(i),fic2_(j)];
                    h(loop,:)=h_(k);
                    type_EL{loop,:}=type_EL_{l};
                    node{loop,:}=node_{m}; node_ID{loop,:}=node_ID_{m};
                    eigval=func_trial(fic(loop,:),h(loop,:),type_EL{loop,:},node{loop,:});
                    result(loop,:)=eigval;
                end
            end
        end
    end
end

ID=[1:loop].';
result_=table(ID,node_ID,fic,h,type_EL,result)

function lm=func_trial(fic,h,type_EL,node)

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
BC=[1 1 0 0 0 0 0 0]

%fictive
scaling.alpha=fic(1);
scaling.alphabar=fic(2);

% free vibration properties
mode=24;


% stiffness
[K,lm]=modulecore2_R2(type_EL,ndof,EL,node,n_avg,BC,mat,scaling,mode);


end
