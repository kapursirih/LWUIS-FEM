%% sample input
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
[Hm,Hmb,Hb,Hs]=mainfunc_E_FGM(Emt,Ecr,h,hn,p,v,kshear,type);
alp=1;
bta=1;
%}
function [M,T] =M_DKMQ_KL(xy,xyloc,u,Hmat,Dmat)

N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)];
P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];
dN=@(s,t) 1/4*[(-1+t) (1-t) (1+t) (-1-t);
  (-1+s) (-1-s) (1+s) (1-s)];
dP=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)
  (s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)];
N_gm=@(s,t) 0.5*[1-t 0 1+t 0
  0 1+s 0 1-s];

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

% indeks
i=[1 2 3 4]; j=[2 3 4 1]; k=[5 6 7 8];

% y_ji, x_ji, L, S, C
yji=y(j)-y(i); xji=x(j)-x(i);
L(k,1)=(xji.^2+yji.^2).^0.5;
S(k)=yji./L(k); C(k)=xji./L(k);

% phi_ij atau phi_k
phi(k)=Db/Ds*12./L(k).^2;

%matriks Au A_phi A_gamma
Au=0.5*[
  -2/L(5) C(5) S(5)  2/L(5) C(5) S(5) 0 0 0 0 0 0
  0 0 0 -2/L(6) C(6) S(6) 2/L(6) C(6) S(6) 0 0 0
  0 0 0 0 0 0 -2/L(7) C(7) S(7) 2/L(7) C(7) S(7)
  2/L(8) C(8) S(8) 0 0 0 0 0 0 -2/L(8) C(8) S(8)];
A_gm=1/2*diag([L(5) L(6) -L(7) -L(8)]);

%invers A_delta_dkmq, A_phi_delta
inv_A_dlt_dkmq=-1.5*diag([1/(1+phi(5)) 1/(1+phi(6)) 1/(1+phi(7)) 1/(1+phi(8))]);
Aph=2/3*diag([phi(5),phi(6),phi(7),phi(8)]);
Aph_dl=-Aph*inv_A_dlt_dkmq;

r=1; gs=[-r -r; r -r; r r; -r r];

s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);
Nst=N(s,t);
dNst=dN(s,t);
J=dNst*[x y]; det_J=det(J);
dNxy=J\dNst; % consist of [dNx(1:4); dNy(1:4)]
dPst=dP(s,t);
dPxy([1 2],k)=J\dPst; % consist of [dPx(5:8); dPy(5:8)]
N_gmst=N_gm(s,t);

%bending part
%Bb lower
Bb_bta=[0 dNxy(1,1) 0 0 dNxy(1,2) 0 0 dNxy(1,3) 0 0 dNxy(1,4) 0
  0 0 dNxy(2,1) 0 0 dNxy(2,2) 0 0 dNxy(2,3) 0 0 dNxy(2,4)
  0 dNxy(2,1) dNxy(1,1) 0 dNxy(2,2) dNxy(1,2) ...
  0 dNxy(2,3) dNxy(1,3) 0 dNxy(2,4) dNxy(1,4)];
Bb_l=Bb_bta;

%Bb higher
Bb_dlt_bta=[
  dPxy(1,5)*C(5) dPxy(1,6)*C(6) dPxy(1,7)*C(7) dPxy(1,8)*C(8)
  dPxy(2,5)*S(5) dPxy(2,6)*S(6) dPxy(2,7)*S(7) dPxy(2,8)*S(8)
  dPxy(2,5)*C(5)+dPxy(1,5)*S(5) dPxy(2,6)*C(6)+dPxy(1,6)*S(6)...
  dPxy(2,7)*C(7)+dPxy(1,7)*S(7) dPxy(2,8)*C(8)+dPxy(1,8)*S(8)];
Bb_h=Bb_dlt_bta*inv_A_dlt_dkmq*Au;

%transverse shear part
Bs=J\N_gmst*A_gm*Aph_dl*Au;

M=Hb*Bb_l*u+Hb*Bb_h*u;
T=Hs*Bs*u;