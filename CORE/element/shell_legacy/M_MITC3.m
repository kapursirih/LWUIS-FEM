function [M,T] = M_MITC3(xy,xyloc,u,Hmat)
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

% indeks
i=[1 2 3]; j=[2 3 1]; k=[4 5 6];

% y_ji, x_ji, L, S, C
yji=y(j)-y(i); xji=x(j)-x(i);

A=(xji(3)*yji(1)-xji(1)*yji(3))/2;

Bb=1/(2*A)*[
  0 -yji(2) 0 0 -yji(3) 0 0 -yji(1) 0
  0 0 xji(2) 0 0 xji(3) 0 0 xji(1)
  0 xji(2) -yji(2) 0 xji(3) -yji(3) 0 xji(1) -yji(1)];


J=[xji(1) yji(1)
  -xji(3) -yji(3)];
det_J=det(J);

gs = [0 0; 1 0; 0 1];
s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);

  Nst=N(s,t);

  Bs_st=1/2*[-2 xji(1)+xji(2)*t yji(1)+yji(2)*t 2 xji(1)+xji(3)*t yji(1)+yji(3)*t 0 xji(1)*t yji(1)*t
    -2 -(xji(3)+xji(2)*s) -(yji(3)+yji(2)*s) 0 -xji(3)*s -yji(3)*s 2 -(xji(3)+xji(1)*s) -(yji(3)+yji(1)*s)];

  Bs=J\Bs_st;
  
M=Hb*Bb*u;
T=Hs*Bs*u;

