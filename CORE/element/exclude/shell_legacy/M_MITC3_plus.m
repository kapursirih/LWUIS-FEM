function [M,T] = M_MITC3_plus(xy,xyloc,u,Hmat)
x=xy(:,1);
y=xy(:,2);
xloc=xyloc(1);
yloc=xyloc(2);
Hm=Hmat{1};
Hmb=Hmat{2};
Hb=Hmat{3};
Hs=Hmat{4};

%function handle
N=@(s,t) [1-s-t s t];
P=@(s,t) 27*(1-s-t)*s*t;
dN=@(s,t) [-1 1 0
  -1 0 1];
dP=@(s,t) -27*[t*(2*s+t-1)
  s*(s+2*t-1)];
% indeks
i=[1 2 3]; j=[2 3 1]; k=[1 2 3];

yji=y(j)-y(i); % y length of side i-j
xji=x(j)-x(i); % x length of side i-j

A=(xji(3)*yji(1)-xji(1)*yji(3))/2;

Bb_u=1/(2*A)*[
  0 -yji(2) 0 0 -yji(3) 0 0 -yji(1) 0
  0 0 xji(2) 0 0 xji(3) 0 0 xji(1)
  0 xji(2) -yji(2) 0 xji(3) -yji(3) 0 xji(1) -yji(1)];

J=[xji(1) yji(1)
  -xji(3) -yji(3)];
det_J=det(J);

gs=[0.5 0; 0.5 0.5; 0 0.5];
w=[1/6 1/6 1/6];
sz=zeros(2,2); kb22=sz; ks22=sz;
sz=zeros(9,2); kb12=sz; ks12=sz;
for n=1:3
  s=gs(n,1); t=gs(n,2);
  Nst=N(s,t);
  dPst=dP(s,t);
  dPxy=J\dPst;
  
  Bb_dlt=[dPxy(1) 0
    0 dPxy(2)
    dPxy(2) dPxy(1)];
  
  Bsu_st_mitc3=1/2*[-2 xji(1)+xji(2)*t yji(1)+yji(2)*t 2 xji(1)+xji(3)*t yji(1)+yji(3)*t 0 xji(1)*t yji(1)*t
    -2 -(xji(3)+xji(2)*s) -(yji(3)+yji(2)*s) 0 -xji(3)*s -yji(3)*s 2 -(xji(3)+xji(1)*s) -(yji(3)+yji(1)*s)];
  
  d_hat=1/6;
  Bsu_st_plus=-d_hat*[0 xji(2)*(3*t-1) yji(2)*(3*t-1) 0 xji(3)*(3*t-1) yji(3)*(3*t-1) 0 xji(1)*(3*t-1) yji(1)*(3*t-1)
    0 xji(2)*(1-3*s) yji(2)*(1-3*s) 0 xji(3)*(1-3*s) yji(3)*(1-3*s) 0 xji(1)*(1-3*s) yji(1)*(1-3*s)];
  
  Bsu_st=Bsu_st_mitc3+Bsu_st_plus;
  
  Bs_dlt_st=1/2* [xji(1) yji(1)
    -xji(3) -yji(3)];
  
  Bs_u=J\Bsu_st;
  Bs_dlt=J\Bs_dlt_st;

  kb22=kb22+Bb_dlt.'*Hb*Bb_dlt*det_J*w(n);
  kb12=kb12+Bb_u.'*Hb*Bb_dlt*det_J*w(n);
  
  ks22=ks22+Bs_dlt.'*Hs*Bs_dlt*det_J*w(n);
  ks12=ks12+Bs_u.'*Hs*Bs_dlt*det_J*w(n);
  
end


gs = [0 0; 1 0; 0 1];
s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);

Nst=N(s,t);
dPst=dP(s,t);
dPxy=J\dPst;

Bb_dlt=[dPxy(1) 0
  0 dPxy(2)
  dPxy(2) dPxy(1)];

Bsu_st_mitc3=1/2*[-2 xji(1)+xji(2)*t yji(1)+yji(2)*t 2 xji(1)+xji(3)*t yji(1)+yji(3)*t 0 xji(1)*t yji(1)*t
  -2 -(xji(3)+xji(2)*s) -(yji(3)+yji(2)*s) 0 -xji(3)*s -yji(3)*s 2 -(xji(3)+xji(1)*s) -(yji(3)+yji(1)*s)];

d_hat=1/6;
Bsu_st_plus=-d_hat*[0 xji(2)*(3*t-1) yji(2)*(3*t-1) 0 xji(3)*(3*t-1) yji(3)*(3*t-1) 0 xji(1)*(3*t-1) yji(1)*(3*t-1)
  0 xji(2)*(1-3*s) yji(2)*(1-3*s) 0 xji(3)*(1-3*s) yji(3)*(1-3*s) 0 xji(1)*(1-3*s) yji(1)*(1-3*s)];

Bsu_st=Bsu_st_mitc3+Bsu_st_plus;

Bs_dlt_st=1/2* [xji(1) yji(1)
  -xji(3) -yji(3)];

Bs_u=J\Bsu_st;
Bs_dlt=J\Bs_dlt_st;


kb21=kb12.';
ks21=ks12.';
k22=kb22+ks22;
k21=kb21+ks21;
Bb=Bb_u-Bb_dlt/k22*k21;
Bs=Bs_u-Bs_dlt/k22*k21;
M=Hb*Bb*u;
T=Hs*Bs*u;

