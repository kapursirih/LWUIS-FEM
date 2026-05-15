function [M,T] = M_DSQ(xy,xyloc,u,Hmat,Dmat,v)
% reff: irwan katili(2021) an improved incompatible DSQ element using free formulation approach

%function handle
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; %shape funct. l-order
P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)]; %shape func. h-order
N_gm=@(s,t) 0.5*[1-t 0 1+t 0
    0 1+s 0 1-s];
dN=@(s,t) 1/4*[(-1+t) (1-t) (1+t) (-1-t);
    (-1+s) (-1-s) (1+s) (1-s)]; %diff. of shape funct. N
dP=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)
    (s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % diff. of shape func. P
  
x=xy(:,1);
y=xy(:,2);
xloc=xyloc(1);
yloc=xyloc(2);

Hm=Hmat{1};
Hmb=Hmat{2};
Hb=Hmat{3};
Hs=Hmat{4};
Dm=Dmat(1);
Dmb=Dmat(2);
Db=Dmat(3);
Ds=Dmat(4);

  
  
%{
tic
clear; clc;
Ecr = 70;
Emt = 380;
p = 2;
h = 0.5;
h0 = -0.2500;
h1 = 0;
h2 = 0.1250;
h3 = 0.2500;
hn = [h0,h1,h2,h3]; %tebal elemen[m]
v = 0.25; %Poisson ratio
kshear=5/6;
SP=[1,1];
x=[0;1;2;1];
y=[0;0;3;2];
type='b';
[Hm,Hmb,Hb,Hs,D,E]=mainfunc_E_FGM(Emt,Ecr,h,hn,p,v,kshear,type);
Db=D(3);
Ds=D(4);
alp=1;
bta=1;
  %}
  
i=[1 2 3 4]; j=[2 3 4 1]; k=[5 6 7 8]; % indeks i j k
  
yji=y(j)-y(i); % y length of side i-j
xji=x(j)-x(i); % x length of side i-j
L(k,1)=(xji.^2+yji.^2).^0.5; % Length of side i-j
S(k)=yji./L(k); C(k)=xji./L(k); %sines and cosines of side i-j

Tu=1/4*[
  0 0 0 0 0 0 0 0 0 0 0 0
  0 0 0 0 0 0 0 0 0 0 0 0
  0 1 0 0 -1 0 0 1 0 0 -1 0
  0 0 0 0 0 0 0 0 0 0 0 0
  0 0 0 0 0 0 0 0 0 0 0 0
  0 0 1 0 0 -1 0 0 1 0 0 -1]; % matrix Tu (39)
  
Bs_dlt=zeros(2,4,4); Bs_u=zeros(2,12,4); % preallocation Bs delta(36) and Bs_u (35)
gs = [0 -1; 1 0; 0 1; -1 0]; % shear point on A_delta_2(48)
Hus=Db/Ds*[1 (1-v)/2 0 0 0 (1+v)/2
           0 0 (1+v)/2 (1-v)/2 1 0]; %matrix H_underscore_s(41)
for n=1:4 % calculate Bs_u and Bs_delta
  s=gs(n,1); t=gs(n,2); % get xi eta coord. for shear point
  dNst=dN(s,t); % calculate diff. of N
  J=dNst*[x y]; % jacobian (32)
  ji=inv(J); % invers jacobian 
  
  tj=[ji(1,1)^2 ji(1,2)^2 2*ji(1,1)*ji(1,2)
      ji(2,1)^2 ji(2,2)^2 2*ji(2,1)*ji(2,2)
      ji(1,1)*ji(2,1) ji(1,2)*ji(2,2) (ji(1,1)*ji(2,2)+ji(1,2)*ji(2,1))]; %[tj] (38)
  Tj=[tj zeros(3)
      zeros(3) tj]; %[Tj](37)
  
  Tdlt = [
    -C(5)*(1-t) 0 -C(7)*(1+t) 0
    0 -C(6)*(1+s) 0 -C(8)*(1-s)
    C(5)*s -C(6)*t -C(7)*s C(8)*t
    -S(5)*(1-t) 0 -S(7)*(1+t) 0
    0 -S(6)*(1+s) 0 -S(8)*(1-s)
    S(5)*s -S(6)*t -S(7)*s S(8)*t];   % [T_delta](40)
  
  Bs_dlt(:,:,n) = Hus*Tj*Tdlt; %[Bs_delta](36)
  Bs_u(:,:,n)=Hus*Tj*Tu; % [Bs_u](35)
end

Ad1t_1=2/3*eye(4); % [A_delta_1](47)
Adlt_2=zeros(4,4); % prealloc. [A_delta_2](48)
for n=1:4 % calculate [A_delta_2]
  Adlt_2(n,:)=[C(4+n) S(4+n)]*Bs_dlt(:,:,n); % [A_delta_2](48)
end
Adlt=Adlt_2-Ad1t_1; % [A_delta](46)

Au_1=0.5*[-2/L(5) C(5) S(5) 2/L(5) C(5) S(5) 0 0 0 0 0 0
          0 0 0 -2/L(6) C(6) S(6) 2/L(6) C(6) S(6) 0 0 0
          0 0 0 0 0 0 -2/L(7) C(7) S(7) 2/L(7) C(7) S(7)
          2/L(8) C(8) S(8) 0 0 0 0 0 0 -2/L(8) C(8) S(8)]; % [Au_1](50)

Au_2=zeros(4,12); % prealloc. [Au_2](52)
for n=1:4 % calculate Au_2
  Au_2(n,:)=[C(4+n) S(4+n)]*Bs_u(:,:,n); % [Au_2](52)
end

Au_dsq=Au_1-Au_2; % [Au] for dsq (49)
An_dsq=Adlt\Au_dsq; % [An] for dsq (45)

% integrasi numerik untuk stiffness
k0=zeros(12); ks=k0; kb=k0; kb_l=k0; kb_lh= k0; kb_hl=k0; kb_h=k0; %preallocatin of matrix K
dPxy=zeros(2,8); %preallocation of deriv. dPx dPy
r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r]; % gauss 2x2 coordinate
w=[1,1,1,1]; % corresponding weight gauss
Bs_dlt=zeros(2,4,4); Bs_u=zeros(2,12,4); % Bs_delta and Bs_u prealloc.
s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);
Nst=N(s,t);
  dNst=dN(s,t);
  J=dNst*[x y]; ji=inv(J); det_J=det(J); %jacobian
  dNxy=J\dNst; % consist of [dNx(1:4); dNy(1:4)]
  dPst=dP(s,t);
  dPxy([1 2],k)=J\dPst; % consist of [dPx(5:8); dPy(5:8)]

  %bending lower part include stiffness lower
  Bb_u=[0 dNxy(1,1) 0 0 dNxy(1,2) 0 0 dNxy(1,3) 0 0 dNxy(1,4) 0
    0 0 dNxy(2,1) 0 0 dNxy(2,2) 0 0 dNxy(2,3) 0 0 dNxy(2,4)
    0 dNxy(2,1) dNxy(1,1) 0 dNxy(2,2) dNxy(1,2) ...
    0 dNxy(2,3) dNxy(1,3) 0 dNxy(2,4) dNxy(1,4)]; % matrix Bb_u (28)
  
  %bending higher part include stiffness higher
  Bb_dlt=[dPxy(1,5)*C(5) dPxy(1,6)*C(6) dPxy(1,7)*C(7) dPxy(1,8)*C(8)
          dPxy(2,5)*S(5) dPxy(2,6)*S(6) dPxy(2,7)*S(7) dPxy(2,8)*S(8)
          dPxy(2,5)*C(5)+dPxy(1,5)*S(5) dPxy(2,6)*C(6)+dPxy(1,6)*S(6)...
          dPxy(2,7)*C(7)+dPxy(1,7)*S(7) dPxy(2,8)*C(8)+dPxy(1,8)*S(8)]; % matrix Bb_delta (30)

  % bending stiffness DSQ (total)
  Bb=Bb_u+Bb_dlt*An_dsq;
  
  tj = [ ji(1,1)^2 ji(1,2)^2 2*ji(1,1)*ji(1,2)
    ji(2,1)^2 ji(2,2)^2 2*ji(2,1)*ji(2,2)
    ji(1,1)*ji(2,1) ji(1,2)*ji(2,2) (ji(1,1)*ji(2,2)+ji(1,2)*ji(2,1))]; % tj(38)
  
  Tj = [tj zeros(3);
        zeros(3) tj]; % Tj (37)
  
  % matriks T_delta
  Tdlt =[-C(5)*(1-t) 0 -C(7)*(1+t) 0
         0 -C(6)*(1+s) 0 -C(8)*(1-s)
         C(5)*s -C(6)*t -C(7)*s C(8)*t
         -S(5)*(1-t) 0 -S(7)*(1+t) 0
         0 -S(6)*(1+s) 0 -S(8)*(1-s)
         S(5)*s -S(6)*t -S(7)*s S(8)*t]; % T_delta (40)
  Bs_u(:,:,n)=Hus*Tj*Tu; % Bs_u(35)
  
  Bs_dlt(:,:,n) = Hus*Tj*Tdlt; % Bs delta (36)
  Bs=Bs_u(:,:,n)+Bs_dlt(:,:,n)*An_dsq; % (55)
  
M=Hb*(Bb)*u;
T=Hs*Bs*u;
