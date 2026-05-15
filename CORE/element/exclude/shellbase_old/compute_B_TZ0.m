%{
clear
clc
x_n=[0 0 0
  10 2 1
  8 8 -1
  4 6 0]
type_n=0;
r=1/sqrt(3)
gs=[-r -r; r -r; r r; -r r];

% gauss at corner node
gs_corners=[-1 -1; 1 -1; 1 1; -1 1];
[a_tld_sub1,a_tld_sub2,a_tld_sup1,a_tld_sup2,...
          a_full,dA_full]=compute_a(gs_corners,x_n);
[n_corners_full]=compute_n(a_tld_sub1,a_tld_sub2,dA_full);

%% looping for B theta z
% gauss at corner node
[a_tld_sub1,a_tld_sub2,a_tld_sup1,a_tld_sup2,a_full,dA_full]=compute_a(gs,x_n);
[n_full]=compute_n(a_tld_sub1,a_tld_sub2,dA_full);
[t1_full,t2_full]=compute_t(type_n,n_full);
C_sup0_full=compute_c_sup0(t1_full,t2_full,a_tld_sup1,a_tld_sup2);

[Bx_thtz,By_thtz,Bbar_thtz] = trial(gs,t1_full,t2_full,C_sup0_full,n_corners_full);
%}

function [Bx_thtz,By_thtz,Bbar_thtz] = compute_B_TZ0(gs,t1_full,t2_full,C_sup0_full,n_corners_full)
% (shape function)
dN_s = @(t) 1/4 * [(-1+t), (1-t), (1+t), (-1-t)];
dN_t = @(s) 1/4 * [(-1+s), (-1-s), (1+s), (1-s)];


%% compute normal vector n, area dA, metric tensor a

%preallocation
Bx_thtz=zeros(1,24,4);
By_thtz=zeros(1,24,4);
Bbar_thtz=zeros(1,24,4);

for loop=1:size(gs,1)
  s=gs(loop,1); t=gs(loop,2);
  
  t1=t1_full(:,loop);
  t2=t2_full(:,loop);
  
  % dNi_x dNi_y(eq.27) size=1x4
  dNx= [dN_s(t); dN_t(s)].'*C_sup0_full(:,1,loop);
  dNy= [dN_s(t); dN_t(s)].'*C_sup0_full(:,2,loop);
  
  % fictive stiffness Bx_theta_z
  Bx_thtz(:,:,loop)=[zeros(1,3) dNx(1)*n_corners_full(:,1).' zeros(1,3) dNx(2)*n_corners_full(:,2).' zeros(1,3) dNx(3)*n_corners_full(:,3).' zeros(1,3) dNx(4)*n_corners_full(:,4).'];
  
  % fictive stiffness By_theta_z
  By_thtz(:,:,loop)=[zeros(1,3) dNy(1)*n_corners_full(:,1).' zeros(1,3) dNy(2)*n_corners_full(:,2).' zeros(1,3) dNy(3)*n_corners_full(:,3).' zeros(1,3) dNy(4)*n_corners_full(:,4).'];
  
  % macneal stiffness
  Bbar_thtz_temp=1/4*[
    2*(t1(1)*dNy(1)-t2(1)*dNx(1)) 2*(t1(2)*dNy(1)-t2(2)*dNx(1)) 2*(t1(3)*dNy(1)-t2(3)*dNx(1)) n_corners_full(:,1).'...
    2*(t1(1)*dNy(2)-t2(1)*dNx(2)) 2*(t1(2)*dNy(2)-t2(2)*dNx(2)) 2*(t1(3)*dNy(2)-t2(3)*dNx(2)) n_corners_full(:,2).'...
    2*(t1(1)*dNy(3)-t2(1)*dNx(3)) 2*(t1(2)*dNy(3)-t2(2)*dNx(3)) 2*(t1(3)*dNy(3)-t2(3)*dNx(3)) n_corners_full(:,3).'...
    2*(t1(1)*dNy(4)-t2(1)*dNx(4)) 2*(t1(2)*dNy(4)-t2(2)*dNx(4)) 2*(t1(3)*dNy(4)-t2(3)*dNx(4)) n_corners_full(:,4).'];
  Bbar_thtz(:,:,loop)=Bbar_thtz_temp;
end
end
