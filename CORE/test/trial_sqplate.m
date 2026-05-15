clear
clc
% input variable as single input
% type_EL='DSQK';
type_EL='DKMQ24 TZ'
RStype=[0 0 1 0 0 0   %down
    0 0 1 0 0 0   %left
    0 0 1 0 0 0 %up
    0 0 1 0 0 0]; %right
mesh=4;
ndof=6;
E=10.92;
h=1;
v=0.3;
kap=5/6;
fb=[0;0;1;0;0;0];
fn=[1 0 0 0 0 0 0];
fd=[1 2 0 0 0 0 0 0];
type_loc='end';
a=1000;
Lx=a/2;
% mesh=128;
% BCtype=[1 1 0   %down
%     1 0 1   %left
%     0 0 1 %up
%     0 1 0]; %right
theta=0;
k=5/6;
type_n='0i';
%generate node, element, and boundary condition
[nodeID,node,EL,RS]=func_platsq_4n(Lx,Lx,mesh,mesh,RStype,ndof,theta); %square plate
[n_avg,num_nod]=func_avg_norm(EL,node);




BC=func_BC_style2(RS); % convert boundary condition style
[mat]=func_mat_isotrop(E,h,v,kap); %generate material

%ID location for result recap
fic=[0 10^-2]
scaling.alpha=E*h^3/12*fic(1);
% scaling.alphabar=E*h/(2*(1+v))*fic(2);
scaling.alphabar=mat.Db*fic(2);


[K,F,u_node]=modulecore1_R3(type_EL,ndof,EL,node,n_avg,BC,mat,fb,fn,scaling,type_n); % generate [stiffness force displacement]
[res]=modulepost1_R2(type_EL,ndof,EL,node,n_avg,u_node,mat,type_n);
[res.M_pr_node]=func_sigpr(res.M_node); % principal moment

typeloc='A'; % node on [A/B/C/D / 1/2/3/4 / corner/edge / down/up/right/left / start/mid/end]
[IDloc]=func_IDloc(nodeID,typeloc); %get ID node

% res_u=u_node(IDloc,:)*u_norm;
% res_M=M_node(IDloc,:)*M_norm;
% res_Mpr=M_pr_node(IDloc,:)*M_norm;
% res_T=T_node(IDloc,:)*T_norm;
scale=10^-2
figure; plot1=trisurf(EL,node(:,1),node(:,2),node(:,3)+res.M_node(:,2)*scale);  view(30,30); axis equal;
plot1.FaceColor='interp';
