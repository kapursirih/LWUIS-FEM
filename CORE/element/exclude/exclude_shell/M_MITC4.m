function [M,T]=M_MITC4(xy,xyloc,u,Hmat,Dmat)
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

x21=x(2)-x(1); %xlength
y21=y(2)-y(1); %ylength
L5=(x21^2+y21^2)^.5; %side length
C5=x21/L5; %cos
S5=y21/L5; %sin

x32=x(3)-x(2);
y32=y(3)-y(2);
L6=(x32^2+y32^2)^.5;
C6=x32/L6;
S6=y32/L6;

x43=x(4)-x(3);
y43=y(4)-y(3);
L7=(x43^2+y43^2)^.5;
C7=x43/L7;
S7=y43/L7;

x14=x(1)-x(4);
y14=y(1)-y(4);
L8=(x14^2+y14^2)^.5;
C8=x14/L8;
S8=y14/L8;


Au1=[-2/L5 C5 S5
    0 0 0
    0 0 0
    2/L8 C8 S8];
Au2=[2/L5 C5 S5
    -2/L6 C6 S6
    0 0 0
    0 0 0];
Au3=[0 0 0
    2/L6 C6 S6
    -2/L7 C7 S7
    0 0 0];
Au4=[0 0 0
    0 0 0
    2/L7 C7 S7
    -2/L8 C8 S8];


Au=.5*[Au1 Au2 Au3 Au4];

Ag=diag([L5/2 L6/2 -L7/2 -L8/2]);


r=1/3*sqrt(3);
gs=[ -r -r; r -r; r r; -r r];
% wi=[1 1 1 1];

s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);


J1=(x(2)-x(1))*(1-t)+(x(3)-x(4))*(1+t);
J2=(y(2)-y(1))*(1-t)+(y(3)-y(4))*(1+t);
J3=(x(4)-x(1))*(1-s)+(x(3)-x(2))*(1+s);
J4=(y(4)-y(1))*(1-s)+(y(3)-y(2))*(1+s);
J= 0.25*[J1 J2
    J3 J4];
j=inv(J);
N1x =j(1,1)*(-1/4*(1-t))+ j(1,2)*(-1/4*(1-s));
N1y=j(2,1)*(-1/4*(1-t))+ j(2,2)*(-1/4*(1-s));
N2x =j(1,1)*(1/4*(1-t))+ j(1,2)*(-1/4*(1+s));
N2y=j(2,1)*(1/4*(1-t))+ j(2,2)*(-1/4*(1+s));
N3x =j(1,1)*(1/4*(1+t))+ j(1,2)*(1/4*(1+s));
N3y =j(2,1)*(1/4*(1+t))+ j(2,2)*(1/4*(1+s));
N4x =j(1,1)*(-1/4*(1+t))+ j(1,2)*(1/4*(1-s));
N4y =j(2,1)*(-1/4*(1+t))+ j(2,2)*(1/4*(1-s));


Bb1=[0 N1x 0
    0 0   N1y
    0 N1y N1x];
Bb2=[0 N2x 0
    0 0   N2y
    0 N2y N2x];
Bb3=[0 N3x 0
    0 0   N3y
    0 N3y N3x];
Bb4=[0 N4x 0
    0 0   N4y
    0 N4y N4x];

Bb=[Bb1 Bb2 Bb3 Bb4];

Nj=[1/2*(1-t) 0 1/2*(1+t) 0
    0 1/2*(1+s) 0 1/2*(1-s)];

Bs=j*Nj*Ag*Au;

% Mi=Hb*(Brc*Hrc+Bh*Hh)*u;
M=Hb*(Bb)*u;
T=Hs*Bs*u;



