function [M,T]=M_DSQK(xy,xyloc,u,Hmat,Dmat,v)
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

xloc=1;
yloc=0;
u=ones(20,1);
z=0;
[Hsig,Htau]=mainfunc_Ez_FGM(Emt,Ecr,h,hn,p,v,kshear,type,z);
%}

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


% indeks i j k
i=1:4;
j=circshift(i,-1);
k=i+4;

% y_ji, x_ji, L_ij atau L_k
yji=y(j)-y(i);
xji=x(j)-x(i);
L(k,1)=(xji.^2+yji.^2).^0.5;

% S dan C
S(k)=yji./L(k);
C(k)=xji./L(k);

% Tu=1/4*[
%     0 0 0 0 0 0 0 0 0 0 0 0
%     0 0 0 0 0 0 0 0 0 0 0 0
%     0 1 0 0 -1 0 0 1 0 0 -1 0
%     0 0 0 0 0 0 0 0 0 0 0 0
%     0 0 0 0 0 0 0 0 0 0 0 0
%     0 0 1 0 0 -1 0 0 1 0 0 -1];

%% menghitung An_dsqk

Bs_dlt=zeros(2,4,4); 
gs = [0 -1; 1 0; 0 1; -1 0];
Hus=Db/Ds*[
    1 (1-v)/2 0 0 0 (1+v)/2
    0 0 (1+v)/2 (1-v)/2 1 0];
% Bs_u=zeros(2,12,4);
for n=1:4
    s=gs(n,1);
    t=gs(n,2);

    
    % derrivative dari N terhadap xi eta
    dNst = 1/4*[
        (-1+t)  (1-t)  (1+t)  (-1-t);
        (-1+s)  (-1-s) (1+s)  (1-s)];
    J=dNst*[x y]; % jacobian
    ji=inv(J); % invers jacobian
    
    % matriks Tj
    tj = [ ji(1,1)^2   ji(1,2)^2      2*ji(1,1)*ji(1,2)    ;
        ji(2,1)^2   ji(2,2)^2      2*ji(2,1)*ji(2,2)    ;
        ji(1,1)*ji(2,1) ji(1,2)*ji(2,2) (ji(1,1)*ji(2,2)+ji(1,2)*ji(2,1))];
    Tj = [tj zeros(3);
        zeros(3) tj];
    
    % matriks T_delta
    Tdlt = [
        -C(5)*(1-t)  0           -C(7)*(1+t)  0
        0           -C(6)*(1+s)  0           -C(8)*(1-s)
        C(5)*s     -C(6)*t     -C(7)*s      C(8)*t
        -S(5)*(1-t)  0           -S(7)*(1+t)  0
        0           -S(6)*(1+s)  0           -S(8)*(1-s)
        S(5)*s     -S(6)*t     -S(7)*s      S(8)*t];
    
    % matriks Bs_delta (untuk A_delta)
    Bs_dlt(:,:,n) = Hus*Tj*Tdlt;
    
    % matriks Bs_u
    % Bs_u(:,:,n)=Hus*Tj*Tu;
end

% matriks  A_delta
Adlt_1 = 2/3*eye(4);
Adlt_2=zeros(4,4);
for n=1:4
    Adlt_2(n,:)=[C(4+n) S(4+n)]*Bs_dlt(:,:,n);
end
% Adlt=Ad1t_1-Adlt_2;
Adlt=Adlt_2-Adlt_1;

% Matriks Au_1
Au_1=0.5*[
    -2/L(5) C(5) S(5)  2/L(5) C(5) S(5)  0      0    0     0      0    0
    0      0    0    -2/L(6) C(6) S(6)  2/L(6) C(6) S(6)  0      0    0
    0      0    0     0      0    0    -2/L(7) C(7) S(7)  2/L(7) C(7) S(7)
    2/L(8) C(8) S(8)  0      0    0     0      0    0    -2/L(8) C(8) S(8)];

% matriks Au_2
% Au_2=zeros(4,12);
% for n=1:4
%     Au_2(n,:)=[C(4+n) S(4+n)]*Bs_u(:,:,n);
% end

% matriks Au dsq
% Au_dsq=Au_1-Au_2;
% Au_dsq=Au_dsq*Rb;

% matriks Au dsqk
Au_dsqk=Au_1;

% matriks An_dsq
% An_dsq=Adlt\Au_dsq;

% matriks An_dsqk
An_dsqk=Adlt\Au_dsqk;

%% integrasi numerik untuk stiffness



%preallocation of derrivatif Px Py
dPx=zeros(1,8);
dPy=zeros(1,8);

r=1; % gauss 2x2 value
gs=[-r -r; r -r; r r; -r r]; % gauss 2x2 coordinate
% w=[1,1,1,1]; % corresponding weight gauss

s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);
    
    % N shape function (l-order)
%     N1=1/4*(1-s)*(1-t);
%     N2=1/4*(1+s)*(1-t);
%     N3=1/4*(1+s)*(1+t);
%     N4=1/4*(1-s)*(1+t);
%     N=[N1 N2 N3 N4];
    
    % P shape function (h-order)
%     P5=0.5*(1-s^2)*(1-t);
%     P6=0.5*(1+s)*(1-t^2);
%     P7=0.5*(1-s^2)*(1+t);
%     P8=0.5*(1-s)*(1-t^2);
%     P=[P5 P6 P7 P8];
    
% derrivatif N1~N4 shape function terhadap xi;eta;
    dNst = 1/4*[
        (-1+t)  (1-t)  (1+t)  (-1-t);
        (-1+s)  (-1-s) (1+s)  (1-s)];
    
    J=dNst*[x y];
    ji=inv(J);
    
    dNx=ji(1,:)*dNst;
    dNy=ji(2,:)*dNst;
    
    dPst=1/2*[
        2*s*(t-1)  (1-t^2)     -2*s*(t+1) -(1-t^2)
        (s^2-1)    -2*t*(s+1)  (1-s^2)    2*t*(s-1)];
    
    dPx(k)=ji(1,:)*dPst;
    dPy(k)=ji(2,:)*dPst;
    
        
    %bending lower part include stiffness lower
    Bb_u=[0 dNx(1) 0      0 dNx(2) 0      0 dNx(3) 0      0 dNx(4) 0
        0 0      dNy(1) 0 0      dNy(2) 0 0      dNy(3) 0 0      dNy(4)
        0 dNy(1) dNx(1) 0 dNy(2) dNx(2) 0 dNy(3) dNx(3) 0 dNy(4) dNx(4)];

    
    %bending higher part include stiffness higher
    Bb_dlt=[
        dPx(5)*C(5)             dPx(6)*C(6)             dPx(7)*C(7)             dPx(8)*C(8)
        dPy(5)*S(5)             dPy(6)*S(6)             dPy(7)*S(7)             dPy(8)*S(8)
        dPy(5)*C(5)+dPx(5)*S(5) dPy(6)*C(6)+dPx(6)*S(6) dPy(7)*C(7)+dPx(7)*S(7) dPy(8)*C(8)+dPx(8)*S(8)];

    %coupling membrane bending stiffness
    Bb= Bb_u + Bb_dlt*An_dsqk;     %3x20 bending lower+higher (Bb only)     

    
    % matriks tj
    tj = [ ji(1,1)^2   ji(1,2)^2      2*ji(1,1)*ji(1,2)    ;
        ji(2,1)^2   ji(2,2)^2      2*ji(2,1)*ji(2,2)    ;
        ji(1,1)*ji(2,1) ji(1,2)*ji(2,2) (ji(1,1)*ji(2,2)+ji(1,2)*ji(2,1))];
    
    % Matriks Tj
    Tj = [tj zeros(3);
        zeros(3) tj];
    
    % matriks T_delta
    Tdlt = [
        -C(5)*(1-t)  0           -C(7)*(1+t)  0
        0           -C(6)*(1+s)  0           -C(8)*(1-s)
        C(5)*s     -C(6)*t     -C(7)*s      C(8)*t
        -S(5)*(1-t)  0           -S(7)*(1+t)  0
        0           -S(6)*(1+s)  0           -S(8)*(1-s)
        S(5)*s     -S(6)*t     -S(7)*s      S(8)*t];
    
    % matriks Bs_delta (untuk Bs_dsqk)
    Bs_dlt(:,:,n) = Hus*Tj*Tdlt;
    
    % shear stiffness
    Bs=Bs_dlt(:,:,n)*An_dsqk;





%% momen
% Mi=Hb*(Brc*Hrc+Bh*Hh)*u;
M=Hb*(Bb)*u;
T=Hs*Bs*u;
