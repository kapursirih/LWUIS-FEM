function [M,T] = M_DKMT(xy,xyloc,u,Hmat,Dmat)
%Ref: Katili et al_2019_A comparative formulation of T3?s, DST, DKMT and MITC3+ 
%     triangular plate elements with new numerical results based on s-norm tests
%Modified: 13/12/21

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
dP=@(s,t)[4-4*t-8*s, 4*t, -4*t
          -4*s, 4*s, 4-8*t-4*s];
        
N_gm=@(s,t)[(1-t) -(2^0.5)*t t
            s (2^0.5)*s (1-s)];

n=[1 2 3]; j=[2 3 1]; k=[1 2 3]; % indeks
     
%Variable definitions
yji=y(j)-y(n); % y length of side i-j
xji=x(j)-x(n); % x length of side i-j
L=(xji.^2+yji.^2).^0.5; % Length of side i-j
S=yji./L; C=xji./L; %sines and cosines of side i-j
A=(xji(3)*yji(1)-xji(1)*yji(3))/2;

J=[xji(1) yji(1)
    -xji(3) -yji(3)]; %jacobian
det_J=det(J); inv_J=inv(J); %determinant and invers of jacobian

A_u=1/2*[
  -2/L(1) C(1) S(1) 2/L(1) C(1) S(1) 0 0 0
  0 0 0 -2/L(2) C(2) S(2) 2/L(2) C(2) S(2)
  2/L(3) C(3) S(3) 0 0 0 -2/L(3) C(3) S(3)];

%bending part
Bb_u=1/(2*A)*[
    0 -yji(2) 0 0 -yji(3) 0 0 -yji(1) 0
    0 0 xji(2) 0 0 xji(3) 0 0 xji(1)
    0 xji(2) -yji(2) 0 xji(3) -yji(3) 0 xji(1) -yji(1)];
Kb_u=Bb_u.'*Hb*Bb_u*A;

%Transverse shear part        
A_gm  = [L(1) 0 0; 0 L(2)/sqrt(2) 0; 0 0 -L(3)];
ph=Db/Ds*12./(L.^2);
inv_A_dlt=-3/2*[1/(1+ph(1)) 0 0
                0 1/(1+ph(2)) 0
                0 0 1/(1+ph(3))];                 
A_ph=-2/3*[ph(1) 0 0; 0 ph(2) 0; 0 0 ph(3)];
A_ph_dlt=A_ph*inv_A_dlt;


% inside isoparametric coordinate
gs = [0 0; 1 0; 0 1];
s=gs(logical(x==xloc)&logical(y==yloc),1);
t=gs(logical(x==xloc)&logical(y==yloc),2);

    Nst=N(s,t);
    Pst=P(s,t);
    N_gmst=N_gm(s,t);
    dNst=dN(s,t);
    dPst=dP(s,t);
    J=dNst*[x y]; inv_J=inv(J); det_J=det(J);
    dPx=inv_J(1,:)*dPst;
    dPy=inv_J(2,:)*dPst;
   
    %Bending part
    Bb_dlt_bt=[
      dPx(1)*C(1) dPx(2)*C(2) dPx(3)*C(3)
      dPy(1)*S(1) dPy(2)*S(2) dPy(3)*S(3)
      dPy(1)*C(1)+dPx(1)*S(1) dPy(2)*C(2)+dPx(2)*S(2) dPy(3)*C(3)+dPx(3)*S(3)];

    Bb=Bb_u+Bb_dlt_bt*inv_A_dlt*A_u;
    
    %Transverse shear part=
    Bs_gmst=N_gmst*A_gm;
    Bs_dlt_btst=Bs_gmst*A_ph_dlt*A_u;
    Bs=J\Bs_dlt_btst;

    %% momen and shear
M=Hb*Bb*u;
T=Hs*Bs*u;

