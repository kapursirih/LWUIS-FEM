close all
clear
clc
type_EL='DKMQ20';
ndof=5;
fic=[0 0];
mesh=64; %mesh pada sisi_b x hook_R1 x hook R2 (nb x 2*nR1 x 3*nR3)
b=20; % arah b
R1=14; % arah R1
R2=46; % arah R2
RStype=[0 0 0 0 0 % arah sepanjang hook pada z=0 
  0 0 0 0 0  % arah sepanjang z pada titik A
  0 0 0 0 0  % arah sepanjang hook pada z=b
  1 1 1 1 1]; % arah sepanjang z pada perletakan
h=2

%input for material
E=3.3*10^3; % modulus young
v=0.3; % poisson ratio
kap=5/6; %shear correction factor
[mat]=func_mat_isotrop(E,h,v,kap); %generate material


[IDmap,node,EL,RS]=func_platsq_4n_hook(b,R1,R2,mesh,RStype,ndof)
[n_avg,num_nod]=func_avg_norm(EL,node);
% figure; plot1=trisurf(EL,node(:,1),node(:,2),node(:,3));  view(15,75); axis equal; hold on
% quiver3(node(:,1),node(:,2),node(:,3),n_avg(:,1),n_avg(:,2),n_avg(:,3)); hold off
BC=func_BC_style2(RS); % convert boundary condition style


%input for force
fb=[0;0;0;0;0]; % body force on dof 1,2,3,..
fd=[1 2 0 0 0 0 0]; % distributed force on dof 1,2,3...
typeloc='BC'; % node on [A/B/C/D / 1/2/3/4 / corner/edge / down/up/right/left / start/mid/end]
ID=func_IDloc(IDmap,typeloc)
fdof=[0 0 0.05 0 0]
[fn]=func_dist_force(node,ID,ndof,fdof)
% typeloc='BC mid'; % node on [A/B/C/D / 1/2/3/4 / corner/edge / down/up/right/left / start/mid/end]
% ID=func_IDloc(IDmap,typeloc)
% fn=[ID 0 0 20 0 0 0]
rho=1; %mass density for mass matrix

%ID location for result recap
scaling.alpha=E*h^3/12*fic(1);
scaling.alphabar=E*h/(2*(1+v))*fic(2);

[K,F,u]=modulecore1_R2(type_EL,ndof,EL,node,n_avg,BC,mat,fb,fn,scaling); % generate [stiffness force displacement]

%normalize result for ID node, normalize and scale node for plotting

% Db=E*h^3/(12*(1-v^2)); u_norm=10^3*Db/(L^4); u_scale=100; %normalization and scaling
u_norm=1; u_scale=1;
u_=u*u_norm; defnode=node+u(:,1:3)*u_norm*u_scale; % apply to displacement
% typeloc='BC mid'; % node on [A/B/C/D / 1/2/3/4 / corner/edge / down/up/right/left / start/mid/end]
% ID=func_IDloc(IDmap,typeloc)

IDres=[ID.' u_(ID,[1:3])] %result on ID

% plot result
% plot result
% %{
figure; plot1=trisurf(EL,node(:,1),node(:,2),node(:,3));  view(30,30); axis equal;
plot1.FaceColor='interp'; 
plot1.FaceAlpha=0.1;
plot1.EdgeColor = 'none';
hold on
plot2=trisurf(EL,defnode(:,1),defnode(:,2),defnode(:,3),'FaceColor','interp');  view(15,75); axis equal;
hold off
% gap=1/100*L
% text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
n = get(gcf,'Number')
figname=strcat('pinched_cylinder\figure',num2str(n))
print(figname,'-dpng')
%}



