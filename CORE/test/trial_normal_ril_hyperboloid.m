clear; clc; close all; format short
% input variable as single input

clear; clc; tic; close all; format short
mesh_=[2 4 6 8 10 12 14 16 18 20 32 64];

type_EL_={'BKWA24 R1' 'BKWA24 AVG R1' 'BKWA24N AVG R1' 'BKWA24N R1' 'BKWA24N2 AVG R1' 'BKWA24NS AVG R1'};
  
type_EL_={'BKWA24 TZ' 'BKWA24 AVG TZ' 'BKWA24N AVG TZ' 'BKWA24N2 AVG TZ' 'BKWA24NS AVG TZ' 'BKWA24NS TZ' 'BKWA24N TZ' ...
  'DKMQ24 TZ' 'DKMQ24 AVG TZ' 'DKMQ24N AVG TZ' 'DKMQ24N TZ'...
  'DKQ24 TZ' 'MITC24 TZ' 'DKQ24 AVG TZ' 'MITC24 AVG TZ'} 
type_EL_={'BKWA24 AVG TZ'}
fic1_=[0];
fic2_=[10^-8];
data_=[
%   -0.36       10^-3
  -0.36*10^-3 10^-4]; %force h


%loop program
sz=length(mesh_);
loop=0;
for l=1:size(data_,1)
  for k=1:length(fic1_)
    for j=1:length(type_EL_)
      for i=1:length(mesh_)
        loop=loop+1;
        mesh(loop,:)=mesh_(i);
        type_EL{loop,:}=type_EL_{j};
        fic(loop,:)=[fic1_(k) fic2_(k)];
        data(loop,:)=data_(l,:);
        [IDres(loop,:),]=loop_program(...
          mesh(loop,:),type_EL{loop,:},fic(loop,:),data(loop,:));
      end
    end
  end
end

recap=table(data,fic,type_EL,mesh,IDres(:,1),IDres(:,2:4),IDres(:,5:7))


function [IDres]=loop_program(mesh,type_EL,fic,data)
type_n=0;
%   type_EL='DKMQ24';
fz=data(1);
h=data(2);

ndof=6;


%input for material
E=2*10^11; % modulus young
v=0.3; % poisson ratio
kap=5/6; %shear correction factor
[mat]=func_mat_isotrop(E,h,v,kap); %generate material

L=1;
RStype=[
  1 1 1 1 1 1 %DA
  0 0 0 0 0 0 %AB
  0 0 0 0 0 0 %BC
  1 0 0 0 1 1]; %CD   symmetry side on half model
% [IDmap,node,EL,RS,RSmap]=func_platsq_4n_hyperbol_V2(L,mesh,RStype,ndof);
[IDmap,node,EL,RS,RSmap,n_avg]=hyperboloid_NRL(L,mesh,RStype,ndof);

[n_avg2,num_nod]=func_avg_norm(EL,node);
BC=func_BC_style2(RS); % convert boundary condition style

% figure
% trisurf(EL,node(:,1),node(:,2),node(:,3)); hold on
% quiver3(node(:,1),node(:,2),node(:,3),RS(:,1+1)*1,RS(:,1+2)*0,RS(:,1+3)*0);
% quiver3(node(:,1),node(:,2),node(:,3),RS(:,1+1)*0,RS(:,1+2)*1,RS(:,1+3)*0);
% quiver3(node(:,1),node(:,2),node(:,3),RS(:,1+1)*0,RS(:,1+2)*0,RS(:,1+3)*1); hold off
% axis equal


%input for force
typeloc='4'; % node on [A/B/C/D / 1/2/3/4 / corner/edge / down/up/right/left / start/mid/end]
[ID]=func_IDloc(IDmap,typeloc); %get ID node
fb=[0;0;fz;0;0;0]; % body force on dof 1,2,3,..
fn=[ID 0 0 0 0 0 0]; % node force on dof 1,2,3...
fd=[1 2 0 0 0 0 0 0]; % distributed force on dof 1,2,3...
rho=1; %mass density for mass matrix

%ID location for result recap
%ID location for result recap
% scaling.alpha=E*h^3/12*fic(1);
% scaling.alphabar=E*h/(2*(1+v))*fic(2);
scaling.alpha=0;
scaling.alphabar=mat.Dm*fic(2);

[K,F,u]=modulecore1_R3(type_EL,ndof,EL,node,n_avg,BC,mat,fb,fn,scaling,type_n);

%normalize result for ID node, normalize and scale node for plotting
% Db=E*h^3/(12*(1-v^2)); u_norm=10^3*Db/(L^4); u_scale=100; %normalization and scaling
u_norm=10000; u_scale=1;
u_=u*u_norm; defnode=node+u(:,1:3)*u_scale; % apply to displacement
IDres=[ID u_(ID,:)]; %result on ID

% plot result
%{
figure; plot1=trisurf(EL,node(:,1),node(:,2),node(:,3));  view(30,30); axis equal;
plot1.FaceColor='interp';
% figure; plot2=trisurf(EL,defnode(:,1),defnode(:,2),defnode(:,3),'FaceColor','interp');  view(15,75); axis equal;
% gap=1/100*L
% text(node(:,1)+gap,node(:,2)+gap,node(:,3)+gap,num2str([1:size(node,1)].'))
n = get(gcf,'Number')
figname=strcat('figure',num2str(n))
print(figname,'-dpng')
%}
end


