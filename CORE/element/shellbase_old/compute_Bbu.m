function [Bm,Bbu,Bbdlt]=compute_Bbu(gs,Rn,t1,t2,n,C0,t_sk)

% (differential of shape function)
dNs = @(t) 1/4 * [(-1+t), (1-t), (1+t), (-1-t)];
dNt = @(s) 1/4 * [(-1+s), (-1-s), (1+s), (1-s)];
dPs = @(s,t) 1/2*[2*s.*(t-1) (1-t.^2) -2*s.*(t+1) -(1-t.^2)]; % first derrivative of quadratic shape function with respect to xi
dPt = @(s,t) 1/2*[(s.^2-1) -2*t.*(s+1) (1-s.^2) 2*t.*(s-1)]; % first derrivative of quadratic shape function with respoect to eta


% size=4x1; extract each xi and eta coordinates
s_list = gs(:, 1);
t_list = gs(:, 2);

% size=4(func)x4(point); apply differential shape function with xi & eta coordinates
dNs_list=dNs(t_list).';
dNt_list=dNt(s_list).';

% size=4(func)x4(point); apply differential shape function P with xi & eta coordinates
dPs_list=dPs(s_list,t_list).';
dPt_list=dPt(s_list,t_list).';

% size=3x4; differentiation of normal vector n corresponding to xi & eta using bilinear shape function
dns=n*dNs_list;
dnt=n*dNt_list;

% size=3x4; differentiation of normal vector n corresponding to x & y
dnx=zeros(3,4);
dny=zeros(3,4);
for loop=1:4
  dnx(:,loop)=[dns(:,loop) dnt(:,loop)]*C0(:,1,loop);
  dny(:,loop)=[dns(:,loop) dnt(:,loop)]*C0(:,2,loop);
end

% size=4(function)x4(point); differentiation of shape function corresponding to x & y
dNx=zeros(4,4);
dNy=zeros(4,4);
for loop=1:4
  dNx(:,loop)= [dNs_list(:,loop) dNt_list(:,loop)]*C0(:,1,loop);
  dNy(:,loop)= [dNs_list(:,loop) dNt_list(:,loop)]*C0(:,2,loop);
end

% size=4(function)x4(point); differentiation of shape function P corresponding to x & y
dPx=zeros(4,4);
dPy=zeros(4,4);
for loop=1:4
dPx(:,loop)= [dPs_list(:,loop) dPt_list(:,loop)]*C0(:,1,loop);
dPy(:,loop)= [dPs_list(:,loop) dPt_list(:,loop)]*C0(:,2,loop);
end

% size=1x4 variable r,s,t,H,K
rr=-dot(t1,dnx);
ss1=-dot(t1,dny);
ss2=-dot(t2,dnx); ss=ss2;
% ss=(ss1+ss2)/2;
tt=-dot(t2,dny);
hh=(rr+tt)./2;
kk=rr.*tt-ss.^2;


% size=3x4x4(point); V1 V2 for each point
V1=zeros(3,4,4); 
V2=zeros(3,4,4);
for loop_j=1:4
  for loop_i=1:4
    V1(:,loop_i,loop_j)=t1(:,loop_j).'*Rn(:,:,loop_i);
    V2(:,loop_i,loop_j)=t2(:,loop_j).'*Rn(:,:,loop_i);
  end
end


% Bm(eq.26) size=3x24
Bm=zeros(3,24,4);
for loop=1:4
  % Bb_delta_bheta (eq.34)
  Bm(:,:,loop)=[
    dNx(1,loop)*t1(:,loop).' 0 0 0 ...
    dNx(2,loop)*t1(:,loop).' 0 0 0 ...
    dNx(3,loop)*t1(:,loop).' 0 0 0 ...
    dNx(4,loop)*t1(:,loop).' 0 0 0
    dNy(1,loop)*t2(:,loop).' 0 0 0 ...
    dNy(2,loop)*t2(:,loop).' 0 0 0 ...
    dNy(3,loop)*t2(:,loop).' 0 0 0 ...
    dNy(4,loop)*t2(:,loop).' 0 0 0
    dNy(1,loop)*t1(:,loop).'+dNx(1,loop)*t2(:,loop).' 0 0 0 ...
    dNy(2,loop)*t1(:,loop).'+dNx(2,loop)*t2(:,loop).' 0 0 0 ...
    dNy(3,loop)*t1(:,loop).'+dNx(3,loop)*t2(:,loop).' 0 0 0 ...
    dNy(4,loop)*t1(:,loop).'+dNx(4,loop)*t2(:,loop).' 0 0 0];
end

% size=1x24x4(point); B_theta_z
B_tz=zeros(1,24,4);
for loop=1:4
  B_tz(:,:,loop)=0.5*[
    t2(:,loop).'*dNx(1,loop)-t1(:,loop).'*dNy(1,loop) 0 0 0 ...
    t2(:,loop).'*dNx(2,loop)-t1(:,loop).'*dNy(2,loop) 0 0 0 ...
    t2(:,loop).'*dNx(3,loop)-t1(:,loop).'*dNy(3,loop) 0 0 0 ...
    t2(:,loop).'*dNx(4,loop)-t1(:,loop).'*dNy(4,loop) 0 0 0];
end

% size=3x24x4(point); additional Bb (from Bb_tz and r,s,t) in Bb_u
Bbrst=zeros(3,24,4);
for loop=1:4
  Bbrst(:,:,loop)=[
    -ss(loop)*B_tz(:,:,loop)
    ss(loop)*B_tz(:,:,loop)
    (rr(loop)-tt(loop))*B_tz(:,:,loop)];
end

% size(3x24x4); Bb_beta
Bbbt=zeros(3,24,4);
for loop=1:4
  Bbbt(:,:,loop)=[
    0 0 0 V1(:,1,loop).'*dNx(1,loop)   ...
    0 0 0 V1(:,2,loop).'*dNx(2,loop)   ...
    0 0 0 V1(:,3,loop).'*dNx(3,loop)   ...
    0 0 0 V1(:,4,loop).'*dNx(4,loop)
    0 0 0 V2(:,1,loop).'*dNy(1,loop)   ...
    0 0 0 V2(:,2,loop).'*dNy(2,loop)   ...
    0 0 0 V2(:,3,loop).'*dNy(3,loop)   ...
    0 0 0 V2(:,4,loop).'*dNy(4,loop)
    0 0 0 V1(:,1,loop).'*dNy(1,loop)+V2(:,1,loop).'*dNx(1,loop)   ...
    0 0 0 V1(:,2,loop).'*dNy(2,loop)+V2(:,2,loop).'*dNx(2,loop)   ...
    0 0 0 V1(:,3,loop).'*dNy(3,loop)+V2(:,3,loop).'*dNx(3,loop)   ...
    0 0 0 V1(:,4,loop).'*dNy(4,loop)+V2(:,4,loop).'*dNx(4,loop)];
end
Bbu=Bbbt+Bbrst;


% size(3x24x4); Bb_beta
Bbdltbt=zeros(3,4,4);
for loop=1:4
  % Bb_delta_bheta (eq.34)
  Bbdltbt(:,:,loop)=[
    t1(:,loop).'*t_sk(:,1)*dPx(1,loop) ...
    t1(:,loop).'*t_sk(:,2)*dPx(2,loop) ...
    t1(:,loop).'*t_sk(:,3)*dPx(3,loop) ...
    t1(:,loop).'*t_sk(:,4)*dPx(4,loop) 
    t2(:,loop).'*t_sk(:,1)*dPy(1,loop) ...
    t2(:,loop).'*t_sk(:,2)*dPy(2,loop) ...
    t2(:,loop).'*t_sk(:,3)*dPy(3,loop) ...
    t2(:,loop).'*t_sk(:,4)*dPy(4,loop)
    t1(:,loop).'*t_sk(:,1)*dPy(1,loop)+t2(:,loop).'*t_sk(:,1)*dPx(1,loop) ...
    t1(:,loop).'*t_sk(:,2)*dPy(2,loop)+t2(:,loop).'*t_sk(:,2)*dPx(2,loop) ...
    t1(:,loop).'*t_sk(:,3)*dPy(3,loop)+t2(:,loop).'*t_sk(:,3)*dPx(3,loop) ...
    t1(:,loop).'*t_sk(:,4)*dPy(4,loop)+t2(:,loop).'*t_sk(:,4)*dPx(4,loop)];
end  
Bbdlt=Bbdltbt;



end