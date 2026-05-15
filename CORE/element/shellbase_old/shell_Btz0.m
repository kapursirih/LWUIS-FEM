function [Bxtz_full,Bytz_full,Bbartz_full] = shell_Btz0(t1_full,t2_full,C0_full,n_corners_full)

% (shape function)
fun_dNs = @(t) 1/4 * [(-1+t), (1-t), (1+t), (-1-t)];
fun_dNt = @(s) 1/4 * [(-1+s), (-1-s), (1+s), (1-s)];


%% compute normal vector n, area dA, metric tensor a

%preallocation
Bxtz_full=zeros(1,24,4);
Bytz_full=zeros(1,24,4);
Bbartz_full=zeros(1,24,4);
r=1/sqrt(3);
gs=[-r -r; r -r; r r; -r r];
for loop=1:4
  s=gs(loop,1); 
  t=gs(loop,2);
  
    C0 = C0_full(:,:,loop);
  t1=t1_full(:,loop);
  t2=t2_full(:,loop);
  
  dNs = fun_dNs(t).';
  dNt = fun_dNt(s).';
  
  % dNi_x dNi_y(eq.27) size=1x4
  dNx= [dNs dNt]*C0(:,1);
  dNy= [dNs dNt]*C0(:,2);
  
  nc1=n_corners_full(:,1).';
  nc2=n_corners_full(:,2).';
  nc3=n_corners_full(:,3).';
  nc4=n_corners_full(:,4).';
  
  % fictive stiffness Bx_theta_z
  Bx_tz=[
    0 0 0 dNx(1)*nc1 ...
    0 0 0 dNx(2)*nc2 ...
    0 0 0 dNx(3)*nc3 ...
    0 0 0 dNx(4)*nc4];
  Bxtz_full(:,:,loop)=Bx_tz;
  
  % fictive stiffness By_theta_z
  By_tz=[
    0 0 0 dNy(1)*nc1 ...
    0 0 0 dNy(2)*nc2 ...
    0 0 0 dNy(3)*nc3 ...
    0 0 0 dNy(4)*nc4];
  Bytz_full(:,:,loop)=By_tz;
  
  % macneal stiffness
  Bbartz=1/4*[
    2*(t1(1)*dNy(1)-t2(1)*dNx(1)) ...
    2*(t1(2)*dNy(1)-t2(2)*dNx(1)) ...
    2*(t1(3)*dNy(1)-t2(3)*dNx(1)) ...
    nc1 ...
    2*(t1(1)*dNy(2)-t2(1)*dNx(2)) ...
    2*(t1(2)*dNy(2)-t2(2)*dNx(2)) ...
    2*(t1(3)*dNy(2)-t2(3)*dNx(2)) ...
    nc2 ...
    2*(t1(1)*dNy(3)-t2(1)*dNx(3)) ...
    2*(t1(2)*dNy(3)-t2(2)*dNx(3)) ...
    2*(t1(3)*dNy(3)-t2(3)*dNx(3)) ...
    nc3 ...
    2*(t1(1)*dNy(4)-t2(1)*dNx(4)) ...
    2*(t1(2)*dNy(4)-t2(2)*dNx(4)) ...
    2*(t1(3)*dNy(4)-t2(3)*dNx(4)) ...
    nc4];
  Bbartz_full(:,:,loop)=Bbartz;
end
end
