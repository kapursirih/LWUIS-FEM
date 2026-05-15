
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
function [M,T] = M_DST(xy,xyloc,u,Hmat,Dmat,v)
% reff: irwan katili(2021) an improved incompatible DSQ element using free formulation approach

x=xy(:,1);
y=xy(:,2);
xloc=xyloc(1);
yloc=xyloc(2);
Hm=Hmat{1};
Hmb=Hmat{2};
Hb=Hmat{3};
Hs=Hmat{4};
Db=Dmat(3); Ds=Dmat(4); % Db and Ds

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

J=[xji(1) yji(1)
  -xji(3) -yji(3)];
det_J=det(J); inv_j=inv(J);
A=(xji(3)*yji(1)-xji(1)*yji(3))/2;

Bb_u=1/(2*A)*[
  0 -yji(2) 0 0 -yji(3) 0 0 -yji(1) 0
  0 0 xji(2) 0 0 xji(3) 0 0 xji(1)
  0 xji(2) -yji(2) 0 xji(3) -yji(3) 0 xji(1) -yji(1)];

tj=[inv_j(1,1)^2 inv_j(1,2)^2 2*inv_j(1,1)*inv_j(1,2)
  inv_j(2,1)^2 inv_j(2,2)^2 2*inv_j(2,1)*inv_j(2,2)
  inv_j(1,1)*inv_j(2,1) inv_j(1,2)*inv_j(2,2) (inv_j(1,1)*inv_j(2,2)+inv_j(1,2)*inv_j(2,1))]; %[tj]

Tj=[tj zeros(3)
  zeros(3) tj]; %[Tj]

T_dlt = [
  -8*C(1) 0 0
  0 0 -8*C(3)
  -4*C(1) 4*C(2) -4*C(3)
  -8*S(1) 0 0
  0 0 -8*S(3)
  -4*S(1) 4*S(2) -4*S(3)];   % [T_delta]

Hus=Db/Ds*[1 (1-v)/2 0 0 0 (1+v)/2
  0 0 (1+v)/2 (1-v)/2 1 0]; %matrix H_underscore_s

Bs_dlt= Hus*Tj*T_dlt; %[Bs_delta](36)

A_dlt=-2/3*[1 0 0;0 1 0;0 0 1]+[C(1) S(1);C(2) S(2);C(3) S(3)]*Bs_dlt;

A_u=0.5*[-2/L(1) C(1) S(1) 2/L(1) C(1) S(1) 0 0 0
  0 0 0 -2/L(2) C(2) S(2) 2/L(2) C(2) S(2)
  2/L(3) C(3) S(3) 0 0 0 -2/L(3) C(3) S(3)]; % [Au_1](50)
A_n=A_dlt\A_u;
Bs=Bs_dlt*A_n;

% integrasi numerik untuk stiffness
gs = [0 0; 1 0; 0 1];
s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);
Nst=N(s,t);
dPst=dP(s,t);

dPxy=J\dPst; % consist of [dPx(5:8); dPy(5:8)]
dPx=dPxy(1,:);
dPy=dPxy(2,:);


% higher order Bending part
Bb_dlt=[dPx(1)*C(1) dPx(2)*C(2) dPx(3)*C(3)
  dPy(1)*S(1) dPy(2)*S(2) dPy(3)*S(3)
  dPy(1)*C(1)+dPx(1)*S(1) dPy(2)*C(2)+dPx(2)*S(2) dPy(3)*C(3)+dPx(3)*S(3)];
Bb=Bb_u+Bb_dlt*A_n;


M=Hb*Bb*u;
T=Hs*Bs*u;
