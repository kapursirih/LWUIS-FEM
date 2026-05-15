function [M,T] = M_T3gm_s_plus(xy,xyloc,u,Hmat,Dmat)
% N=@(s,t) [1-s-t s t];
% dN=@(s,t) [-1 1 0
%            -1 0 1];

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

N=@(s,t) [1-s-t s t];
dN=@(s,t) [-1 1 0
           -1 0 1];
P=@(s,t) [4*(1-s-t)*s 4*s*t 4*(1-s-t)*t];
dP=@(s,t) [
  4-4*t-8*s 4*t -4*t
  -4*s 4*s 4-8*t-4*s];

% indeks
i=[1 2 3]; j=[2 3 1]; k=[1 2 3];

% yji, xji, L, S, Area
yji=y(j)-y(i); xji=x(j)-x(i);
L(k,1)=(xji.^2+yji.^2).^0.5;
S(k)=yji./L(k); C(k)=xji./L(k);
Ar=0.5*(xji(3)*yji(1)-xji(1)*yji(3));

%lower order Bending part
Bb_u = 1/(2*Ar)*[0 -yji(2) 0 0 -yji(3) 0 0 -yji(1) 0
    0 0 xji(2) 0 0 xji(3) 0 0 xji(1)
    0 xji(2) -yji(2) 0 xji(3) -yji(3) 0 xji(1) -yji(1)]; %ok

% higher order bending part
ph(k)=Db/Ds*12./(L(k).^2);
phi_dlt = -3/2*[1/(1+ph(1)) 0 0
    0 1/(1+ph(2)) 0
    0 0 1/(1+ph(3))];    %ok
phi_gm_dlt=[ph(1)/(1+ph(1)) 0 0
    0 ph(2)/(1+ph(2)) 0
    0 0 ph(3)/(1+ph(3))];

%shear part
A_u=0.5*[
    -2/L(1) C(1) S(1) 2/L(1) C(1) S(1) 0 0 0
    0 0 0 -2/L(2) C(2) S(2) 2/L(2) C(2) S(2)
    2/L(3) C(3) S(3) 0 0 0 -2/L(3) C(3) S(3)];
A=[C(1)*S(3)-C(3)*S(1)
    C(2)*S(1)-C(1)*S(2)
    C(3)*S(2)-C(2)*S(3)];

% inside isoparametric coordinate
gs = [0 0; 1 0; 0 1];
s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);
lmd=1-s-t;

    Nst=N(s,t);
    dNst=dN(s,t);
    J=dNst*[x y];
    det_J=det(J);
    dPst=dP(s,t);

dPxy=J\dPst; % consist of [dPx(5:8); dPy(5:8)]
dPx=dPxy(1,:);
dPy=dPxy(2,:);
Bs_gm=[S(3)/A(1)*lmd-S(2)/A(2)*s S(1)/A(2)*s-S(3)/A(3)*t S(2)/A(3)*t-S(1)/A(1)*lmd
    C(2)/A(2)*s-C(3)/A(1)*lmd C(3)/A(3)*t-C(1)/A(2)*s C(1)/A(1)*lmd-C(2)/A(3)*t];

% higher order Bending part
Bb_dlt=[dPx(1)*C(1) dPx(2)*C(2) dPx(3)*C(3)
  dPy(1)*S(1) dPy(2)*S(2) dPy(3)*S(3)
  dPy(1)*C(1)+dPx(1)*S(1) dPy(2)*C(2)+dPx(2)*S(2) dPy(3)*C(3)+dPx(3)*S(3)];


%% momen and shear
Bb=Bb_u+Bb_dlt*phi_dlt*A_u;
M=Hb*Bb*u;
Bs=Bs_gm*phi_dlt*A_u;
T=Hs*Bs*u;
end