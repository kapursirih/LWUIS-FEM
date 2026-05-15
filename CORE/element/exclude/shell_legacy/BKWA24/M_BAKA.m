%% sample input for checking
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

function [M,T]=M_BAKA(xy,xyloc,u,Hmat,Dmat)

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

% handle function N P N_gm dN dP
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)];
P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];
N_gm=@(s,t) 0.5*[1-t 0 1+t 0
    0 1+s 0 1-s];
dN=@(s,t) 1/4*[(-1+t) (1-t) (1+t) (-1-t);
    (-1+s) (-1-s) (1+s) (1-s)];
dP=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)
    (s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)];

% indeks
i=[1 2 3 4]; j=[2 3 4 1]; k=[5 6 7 8];

% y_ji, x_ji, L, S, C
yji=y(j)-y(i); xji=x(j)-x(i);
L(k,1)=(xji.^2+yji.^2).^0.5;
S(k)=yji./L(k); C(k)=xji./L(k);

%matriks Au A_dlt A_gm
A_u=0.5*[
    -2/L(5) C(5) S(5)  2/L(5) C(5) S(5)  0      0    0     0      0    0
    0      0    0    -2/L(6) C(6) S(6)  2/L(6) C(6) S(6)  0      0    0
    0      0    0     0      0    0    -2/L(7) C(7) S(7)  2/L(7) C(7) S(7)
    2/L(8) C(8) S(8)  0      0    0     0      0    0    -2/L(8) C(8) S(8)];
A_dlt=2/3*diag([1 1 1 1]);
A_gm=1/2*diag([L(5) L(6) -L(7) -L(8)]);

r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
wi=[1,1,1,1]; wj=[1,1,1,1];
Kb_dlt=zeros(4);
Kb_dltu=zeros(4,12);
Ks_dlt=zeros(4);
Ks_dltu =zeros(4,12);
for n=1:4
    s=gs(n,1); t=gs(n,2);
    N_gmst=N_gm(s,t);
    dNst=dN(s,t);
    dPst=dP(s,t);
    
    J=dNst*[x y];
    inv_j=inv(J);
    
    dNx=inv_j(1,:)*dNst;
    dNy=inv_j(2,:)*dNst;
    dPx(k)=inv_j(1,:)*dPst;
    dPy(k)=inv_j(2,:)*dPst;
    
    Bb_u=[0 dNx(1) 0 0 dNx(2) 0 0 dNx(3) 0 0 dNx(4) 0
        0 0 dNy(1) 0 0 dNy(2) 0 0 dNy(3) 0 0 dNy(4)
        0 dNy(1) dNx(1) 0 dNy(2) dNx(2) ...
        0 dNy(3) dNx(3) 0 dNy(4) dNx(4)];
    
    Bb_dlt=[
        dPx(5)*C(5) dPx(6)*C(6) dPx(7)*C(7) dPx(8)*C(8)
        dPy(5)*S(5) dPy(6)*S(6) dPy(7)*S(7) dPy(8)*S(8)
        dPy(5)*C(5)+dPx(5)*S(5) dPy(6)*C(6)+dPx(6)*S(6) ...
        dPy(7)*C(7)+dPx(7)*S(7) dPy(8)*C(8)+dPx(8)*S(8)];
    
    % shear part
    Bs_gm=inv_j*N_gmst*A_gm;
    Bs_u=Bs_gm*A_u;
    Bs_dlt=Bs_gm*A_dlt;
    
    Kb_dlt=Kb_dlt+(Bb_dlt.'*Hb*Bb_dlt)*det(J)*wi(n)*wj(n);
    Kb_dltu=Kb_dltu+(Bb_dlt.'*Hb*Bb_u)*det(J)*wi(n)*wj(n);
    Ks_dlt=Ks_dlt + Bs_dlt.'*Hs*Bs_dlt*det(J)*wi(n)*wj(n);
    Ks_dltu=Ks_dltu + Bs_dlt.'*Hs*Bs_u*det(J)*wi(n)*wj(n);
end
K21=Kb_dltu+Ks_dltu; K22=Kb_dlt+Ks_dlt;


r=1; gs=[-r -r; r -r; r r; -r r];
s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);

N_gmst=N_gm(s,t);
dNst=dN(s,t);
dPst=dP(s,t);

J=dNst*[x y];
inv_j=inv(J);
dNx=inv_j(1,:)*dNst;
dNy=inv_j(2,:)*dNst;
dPx(k)=inv_j(1,:)*dPst;
dPy(k)=inv_j(2,:)*dPst;

% bending part
Bb_u=[0 dNx(1) 0 0 dNx(2) 0 0 dNx(3) 0 0 dNx(4) 0
    0 0 dNy(1) 0 0 dNy(2) 0 0 dNy(3) 0 0 dNy(4)
    0 dNy(1) dNx(1) 0 dNy(2) dNx(2) ...
    0 dNy(3) dNx(3) 0 dNy(4) dNx(4)];
Bb_dlt=[
    dPx(5)*C(5) dPx(6)*C(6) dPx(7)*C(7) dPx(8)*C(8)
    dPy(5)*S(5) dPy(6)*S(6) dPy(7)*S(7) dPy(8)*S(8)
    dPy(5)*C(5)+dPx(5)*S(5) dPy(6)*C(6)+dPx(6)*S(6) ...
    dPy(7)*C(7)+dPx(7)*S(7) dPy(8)*C(8)+dPx(8)*S(8)];
% shear part
Bs_gm=inv_j*N_gmst*A_gm;
Bs_u=Bs_gm*A_u;
Bs_dlt=Bs_gm*A_dlt;

Bb=Bb_u-Bb_dlt*inv(K22)*K21;
Bs=Bs_u-Bs_dlt*inv(K22)*K21;

% Mi=Hb*(Brc*Hrc+Bh*Hh)*u;
M=Hb*(Bb)*u;
T=Hs*Bs*u;
end

