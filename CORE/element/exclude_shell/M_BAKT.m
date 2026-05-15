function [M,T] = M_BAKT(xy,xyloc,u,Hmat,Dmat)
%Ref: Katili et al_2019_A comparative formulation of T3?s, DST, DKMT and MITC3+
%     triangular plate elements with new numerical results based on s-norm tests
%Modified: 13/12/21

x=xy(:,1);
y=xy(:,2);
xloc=xyloc(1);
yloc=xyloc(2);

% material matrix
% Hm=Hmat{1};
% Hmb=Hmat{2};
Hb=Hmat{3};
Hs=Hmat{4};
% Db=Dmat(3); Ds=Dmat(4); % Db and Ds

%function handle
N=@(s,t) [1-s-t s t];
P=@(s,t) [4*(1-s-t)*s 4*s*t 4*(1-s-t)*t];
dN=@(s,t) [
    -1 1 0
    -1 0 1];
dP=@(s,t) [
  4-4*t-8*s 4*t -4*t
  -4*s 4*s 4-8*t-4*s];

i=[1 2 3]; j=[2 3 1]; k=[1 2 3]; % indeks i j k
yji=y(j)-y(i); % y length of side i-j
xji=x(j)-x(i); % x length of side i-j
L(k,1)=(xji.^2+yji.^2).^0.5; % Length of side i-j
S(k)=yji./L(k); C(k)=xji./L(k); %sines and cosines of side i-j
Ar=(xji(3)*yji(1)-xji(1)*yji(3))/2; % area
A=[C(1)*S(3)-C(3)*S(1) C(2)*S(1)-C(1)*S(2) C(3)*S(2)-C(2)*S(3)];
J=[xji(1) yji(1)
  -xji(3) -yji(3)]; % jacobian
det_J=det(J); % determinant jacobian
% inv_j=inv(J); % invers of jacobian

% lower bending stiffness
Bb_u=1/(2*Ar)*[
  0 -yji(2) 0 0 -yji(3) 0 0 -yji(1) 0
  0 0 xji(2) 0 0 xji(3) 0 0 xji(1)
  0 xji(2) -yji(2) 0 xji(3) -yji(3) 0 xji(1) -yji(1)];

% lower and higher shear stiffness
A_u=0.5*[-2/L(1) C(1) S(1) 2/L(1) C(1) S(1) 0 0 0
  0 0 0 -2/L(2) C(2) S(2) 2/L(2) C(2) S(2)
  2/L(3) C(3) S(3) 0 0 0 -2/L(3) C(3) S(3)]; % [Au_1](50)
A_dlt=2/3*[1 0 0;0 1 0;0 0 1];
gs = [0.5 0; 0.5 0.5; 0 0.5]; % gauss point
w = [1/6 1/6 1/6]; % weight
Kb_dlt=zeros(3,3); % preallocate higher bending stiffness
Ks_dlt=zeros(3,3); % preallocate higher shear stiffness
Ks_u_dlt=zeros(9,3); % preallocate lower higher couple shear stiffness
for n=1:3 %numerical integration of stiffness matrix Kb and Ks
  s=gs(n,1); t=gs(n,2); lmd=1-s-t;
  dPst=dP(s,t);
  dPxy=J\dPst; % consist of [dPx(5:8); dPy(5:8)]
  dPx=dPxy(1,:);
  dPy=dPxy(2,:);
  
  Bb_dlt=[dPx(1)*C(1) dPx(2)*C(2) dPx(3)*C(3)
    dPy(1)*S(1) dPy(2)*S(2) dPy(3)*S(3)
    dPy(1)*C(1)+dPx(1)*S(1) dPy(2)*C(2)+dPx(2)*S(2) dPy(3)*C(3)+dPx(3)*S(3)];
  
  Kb_dlt=Kb_dlt+Bb_dlt.'*Hb*Bb_dlt*det_J*w(n); % higher bending stiffness
  
  Bs_gm=[S(3)/A(1)*lmd-S(2)/A(2)*s S(1)/A(2)*s-S(3)/A(3)*t S(2)/A(3)*t-S(1)/A(1)*lmd
    C(2)/A(2)*s-C(3)/A(1)*lmd C(3)/A(3)*t-C(1)/A(2)*s C(1)/A(1)*lmd-C(2)/A(3)*t];
  
  Bs_dlt=Bs_gm*A_dlt;
  Ks_dlt=Ks_dlt+Bs_dlt.'*Hs*Bs_dlt*det_J*w(n); % higher shear stiffness
  Bs_u=Bs_gm*A_u;
  Ks_u_dlt=Ks_u_dlt+Bs_u.'*Hs*Bs_dlt*det_J*w(n);
end


% inside isoparametric coordinate
gs = [0 0; 1 0; 0 1];
s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);
lmd=1-s-t;
Nst=N(s,t);  Pst=P(s,t);
dPst=dP(s,t);
dPxy=J\dPst; % consist of [dPx(5:8); dPy(5:8)]
dPx=dPxy(1,:);
dPy=dPxy(2,:);

%Bending part
Bb_dlt=[dPx(1)*C(1) dPx(2)*C(2) dPx(3)*C(3)
  dPy(1)*S(1) dPy(2)*S(2) dPy(3)*S(3)
  dPy(1)*C(1)+dPx(1)*S(1) dPy(2)*C(2)+dPx(2)*S(2) dPy(3)*C(3)+dPx(3)*S(3)];

Bs_gm=[S(3)/A(1)*lmd-S(2)/A(2)*s S(1)/A(2)*s-S(3)/A(3)*t S(2)/A(3)*t-S(1)/A(1)*lmd
  C(2)/A(2)*s-C(3)/A(1)*lmd C(3)/A(3)*t-C(1)/A(2)*s C(1)/A(1)*lmd-C(2)/A(3)*t];

Bs_u=Bs_gm*A_u;
Bs_dlt=Bs_gm*A_dlt;

%final element stiffness
K_dlt=Kb_dlt+Ks_dlt;
K_u_dlt=Ks_u_dlt;
K_dlt_u=K_u_dlt.';

% momen and shear
dlt_bt_n=K_dlt\K_dlt_u;
M=Hb*(Bb_u-Bb_dlt*dlt_bt_n)*u;
T=Hs*(Bs_u*u-Bs_dlt*dlt_bt_n)*u;
end

