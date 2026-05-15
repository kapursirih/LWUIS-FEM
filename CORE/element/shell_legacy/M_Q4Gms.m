function [M,T] = M_Q4Gms(xy,xyloc,u,Hmat,Dmat)

%Ref: Katili et al_2021_On static and free vibration analysis of FGM plates
%     using an efficient quadrilateral finite element based on DSPM

% function handle
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)];
dN=@(s,t) 1/4*[(-1+t) (1-t) (1+t) (-1-t);
    (-1+s) (-1-s) (1+s) (1-s)];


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
  
% index for x_ji, y_ji, s, C
i=[1 2 3 4]; j=[2 3 4 1]; k=[5 6 7 8];

% y_ji, x_ji, L, S, C
yji=y(j)-y(i); xji=x(j)-x(i);
L(k,1)=(xji.^2+yji.^2).^0.5;
S(k)=yji./L(k); C(k)=xji./L(k);

A=[C(5)*S(8)-C(8)*S(5) C(6)*S(5)-C(5)*S(6) ...
    C(7)*S(6)-C(6)*S(7) C(8)*S(7)-C(7)*S(8)];

Au=0.5*[
    -2/L(5) C(5) S(5)  2/L(5) C(5) S(5) 0 0 0 0 0 0
    0 0 0 -2/L(6) C(6) S(6) 2/L(6) C(6) S(6) 0 0 0
    0 0 0 0 0 0 -2/L(7) C(7) S(7) 2/L(7) C(7) S(7)
    2/L(8) C(8) S(8) 0 0 0 0 0 0 -2/L(8) C(8) S(8)];

%Numerical integration Gauss quadrature 2x2
r=1; gs=[-r -r; r -r; r r; -r r];
s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);
dNst=dN(s,t); % derrivation of N correspond to xi eta
    J=dNst*[x y]; det_J=det(J); %jacobian
    Nst=N(s,t);    %Shape function N
    dNxy=J\dNst; % derrivation of N coresspond to x-y, consist of [dNx(1:4); dNy(1:4)]
    
    %Bending part
    Bb=[0 dNxy(1,1) 0 0 dNxy(1,2) 0 0 dNxy(1,3) 0 0 dNxy(1,4) 0
        0 0 dNxy(2,1) 0 0 dNxy(2,2) 0 0 dNxy(2,3) 0 0 dNxy(2,4)
        0 dNxy(2,1) dNxy(1,1) 0 dNxy(2,2) dNxy(1,2) ...
        0 dNxy(2,3) dNxy(1,3) 0 dNxy(2,4) dNxy(1,4)];
    
    %Transverse shear part
    Bsg([1 2],1)=[(S(8)/A(1)*Nst(1)-S(6)/A(2)*Nst(2)); (C(6)/A(2)*Nst(2)-C(8)/A(1)*Nst(1))];
    Bsg([1 2],2)=[(S(5)/A(2)*Nst(2)-S(7)/A(3)*Nst(3)); (C(7)/A(3)*Nst(3)-C(5)/A(2)*Nst(2))];
    Bsg([1 2],3)=[(S(6)/A(3)*Nst(3)-S(8)/A(4)*Nst(4)); (C(8)/A(4)*Nst(4)-C(6)/A(3)*Nst(3))];
    Bsg([1 2],4)=[(S(7)/A(4)*Nst(4)-S(5)/A(1)*Nst(1)); (C(5)/A(1)*Nst(1)-C(7)/A(4)*Nst(4))];
    Bs=Bsg*Au;

M=Hb*(Bb)*u;
T=Hs*Bs*u;


