%%
% Reference
% [1] 1Irwan Katili, Jean-Lousi Batoz, Imam Jauhari Maknun, Aziz Hamdouni (2015) the development of DKMQ plate bending element for thick to thin shell analysis based on Naghdi/Reissner/Mindlin Shell theory
% [2] Wawan Chendrawan (1996) (Thesis) formulasi dan evaluasi dinamik getaran beban elemen cangkang discrete kirchhoff mindlin quadrilateral 24 DOF (DKMQ24)

% notasi _ : underscript __: upperscript

clear
clc
format short
%%
% *BOLD TEXT*

% anonymous functions
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta


syms x1 y1 z1 x2 y2 z2 x3 y3 z3 x4 y4 z4 s t z
x_i  =[1 2 9
  6 5 4
  10 11 12
  3 8 7]; % example of coordinate of

s=0
t=0
z=1

u    =[1 2 3
  1 2 3
  1 2 3
  1 2 3]

a_1=(dN_s(t)*x_i).'; % covariant base (eq. 4)
a_2=(dN_t(s)*x_i).'; % covariant base (eq. 4)

a(1,1)=dot(a_1,a_1); % metric tensor (eq. 7)
a(1,2)=dot(a_1,a_2); % metric tensor (eq. 7)
a(2,1)=dot(a_2,a_1); % metric tensor (eq. 7)
a(2,2)=dot(a_2,a_2); % metric tensor (eq. 7)

n_=cross(a_1,a_2)/sqrt(det(a))% normal vector unit (eq.5)
F_0=[a_1 a_2 n_] % vector base covariant at z=0 (eq.5)

a__=[a_1 a_2]/a; % contravariant vector (eq.10)
a__1=a__(:,1); % contravariant vector (eq.10)
a__2=a__(:,2); % contravariant vector (eq.10)

% a__1=1/det(a)*(a(2,2)*a_1-a(1,2)*a_2);
% a__2=1/det(a)*(-a(2,1)*a_1+a(1,1)*a_2);


k_=[0;0;1] % vector unit k global
if (n_==k_ | n_==-k_); t_1=[1;0;0]; else t_1=cross(n_,k_); end % vector t1 (eq.13)
t_2=cross(n_,t_1) % vector t2 (eq.13)
Q=[t_1 t_2 n_]% relation of differential calc between global and local coordinate (eq.13)

C__0=a__.'*[t_1 t_2]; % relation of differential calc between isoparametric and local coodrinate (eq.14)


% syms dn_s dn_t % let assume first
dn_s=[1;1;0];
dn_t=[-1;-1;0];

F_n=[dn_s dn_t [0;0;0]] % eq.15
F_z=F_0+z*F_n % eq.15

b_n=F_0\F_n % eq. 16
b_n=[a__.'*[dn_s dn_t] [0;0]; [0 0 0]] % eq. 16







%%
% mencoba generate sampling titik p dan q pada 1 element
% diasumsikan 1 element terdiri dari 4 titik non coplanar dan displacementnya
% hasil sampling dicoba plot scatter
clear
clc
format short

% anonymous functions
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta


syms x1 y1 z1 x2 y2 z2 x3 y3 z3 x4 y4 z4 s t z
x_i  =[1 2 9
  6 5 4
  10 11 12
  3 8 7]; % example of coordinate of

s=0
t=0
z=1

u    =[0 0 1
  0 0 2
  0 0 3
  0 0 4]
%vector normal n on edge point
gs=[-1 -1; 1 -1; 1 1; -1 1]; % all edge point on isoparametric coordinate system
for i=1:size(gs,1)
  s=gs(i,1); t=gs(i,2);
  
  a_1=(dN_s(t)*x_i).'; % covariant base (eq. 4)
  a_2=(dN_t(s)*x_i).'; % covariant base (eq. 4)
  
  a(1,1)=dot(a_1,a_1); % metric tensor (eq. 7)
  a(1,2)=dot(a_1,a_2); % metric tensor (eq. 7)
  a(2,1)=dot(a_2,a_1); % metric tensor (eq. 7)
  a(2,2)=dot(a_2,a_2); % metric tensor (eq. 7)
  
  n_i(:,i)=cross(a_1,a_2)/sqrt(det(a))% normal vector unit (eq.5)
end



[gs_y,gs_x] = meshgrid(-1:0.25:1)
gs=[reshape(gs_x,[],1) reshape(gs_y,[],1)]
for i=1:size(gs,1)
  s=gs(i,1); t=gs(i,2); % get xi and eta coordinate
  
  a_1=(dN_s(t)*x_i).'; a_2=(dN_t(s)*x_i).'; % covariant base (eq. 4)
  
  a=[dot(a_1,a_1) dot(a_1,a_2);
    dot(a_2,a_1) dot(a_2,a_2)]; % metric tensor (eq. 7)
  
  a__=[a_1 a_2]/a; a__1=a__(:,1); a__2=a__(:,2); % contravariant vector (eq.10)
  
  n_=cross(a_1,a_2)/sqrt(det(a))% normal vector unit (eq.5)
  
  k_=[0 0 1] % vector unit k global
  if (n_==k_ | n_==-k_); t_1=[1 0 0]; else t_1=cross(n_,k_); end % vector t1 (eq.13)
  t_2=cross(n_,t_1) % vector t2 (eq.13)
  
  C__0=a__.'*[t_1.' t_2.']; % relation of differential calc between isoparametric and local coodrinate (eq.14)
  
  
  x_p(i,:)=(N(s,t)*x_i).';
  x_q(i,:)=x_p(i,:)+z*N(s,t)*n_i.';
  n_q(i,:)=n_.'
  t_1q(i,:)=t_1
  t_2q(i,:)=t_2
  u_p(i,:)=N(s,t)*u;
end

scatter3(x_p(:,1),x_p(:,2),x_p(:,3),'.')
hold on
% scatter3(x_q(:,1),x_q(:,2),x_q(:,3),'.')
quiver3(x_p(:,1),x_p(:,2),x_p(:,3),n_q(:,1),n_q(:,2),n_q(:,3))
quiver3(x_p(:,1),x_p(:,2),x_p(:,3),t_1q(:,1),t_1q(:,2),t_1q(:,3))
quiver3(x_p(:,1),x_p(:,2),x_p(:,3),t_2q(:,1),t_2q(:,2),t_2q(:,3))
% quiver3(x_q(:,1),x_q(:,2),x_q(:,3),u_p(:,1),u_p(:,2),u_p(:,3))
hold off
axis equal

%%

clear
clc
syms Db Ds v k_ h E

% (shape function)
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
Ngm=@(s,t) 1/2*[1-t 0 1+t 0; 0 1+s 0 1-s];


% example of element's coordinate
x_i  =[0 3 3
  6 2 1
  9 6 2
  3 10 0]; 
%{
% x_i  =[0 0 0
%   4 0 0
%   4 4 0
%   0 4 0]; % example of coordinate of
  s=0
t=0
z=1
%}

% material
Dm=E*h/(1-v^2)
Db=E*h^3/(12*(1-v^2))  
Ds=k_*E*h/(2*(1+v))
Hm=Dm*[1 v 0
       v 1 0
       0 0 (1-v)/2]
Hb=Db*[1 v 0
       v 1 0
       0 0 (1-v)/2]
Hs=[1 0
    0 1]
  
% preallocation before looping (edge point)
gs=[-1 -1; 1 -1; 1 1; -1 1];

%looping for vector normal n on edge point
for loop=1:size(gs,1)
  % xi & eta; get xi & eta coordinate-i from gauss point list
  s=gs(loop,1); t=gs(loop,2);
  
  % a_1 & a_2 (eq. 4); size=3x1; covariant base
  a_1=(dN_s(t)*x_i).'; a_2=(dN_t(s)*x_i).';
  
  % a (eq. 7) size=2x2; metric tensor
  a=[dot(a_1,a_1) dot(a_1,a_2);
    dot(a_2,a_1) dot(a_2,a_2)];
   
  % dA(eq.9) root of determinant of metric tensor a, if it calculate on gauss point, it is equal to the part of area element
  dA=sqrt(det(a))
  
  % vector n_edge (eq.5) size=3x1; normal vector unit on edge (node)
  n_i(:,loop)=cross(a_1,a_2)/dA
  
  % RN (eq.21)
  RN_1i(:,:,loop)=[0 ;-n_i(3,loop); n_i(2,loop)]
  RN_2i(:,:,loop)=[n_i(3,loop); 0; -n_i(1,loop)]
  RN_3i(:,:,loop)=[-n_i(2,loop); n_i(1,loop); 0]
  RN_i(:,:,loop)=[RN_1i(:,:,loop) RN_2i(:,:,loop) RN_3i(:,:,loop)]
  
  % vector n_edge recap
  n_e(loop,:)=n_i(:,loop).'
  
end


% Lk
i=[1 2 3 4]; j=[2 3 4 1]; k=[5 6 7 8];
x_ji=x_i(j,:)-x_i(i,:);

% Length of the element's side
Lk=vecnorm(x_ji,2,2)

%t_sk (eq.22)
t_sk=(x_ji./Lk).'

% normal vector on mid of k side
n_k=1/2*(n_e(i,:)+n_e(j,:))/2
nx_k=n_k(:,1); ny_k=n_k(:,2); nz_k=n_k(:,3);

%phi_k (eq.45)
% phi_k=Db/Ds*12./Lk.^2
phi_k=2/(k_*(1-v))*h^2/Lk.^2

% A_delta(eq.60) size=4x4
A_phi=-2/3*diag(phi_k);

% A_gamma(eq.38) size=4x4
A_gm=1/2*diag([Lk(1) Lk(2) -Lk(3) -Lk(4)]);

% A_delta(eq.60) size=4x4
A_dlt=-2/3*diag(1+phi_k);


% A_u(eq.58 & 59)
A_u=[-nx_k(1)/Lk(1) -ny_k(1)/Lk(1) -nz_k(1)/Lk(1)  1/2*t_sk(:,1).'*RN_i(:,1,1) 1/2*t_sk(:,1).'*RN_i(:,2,1) 1/2*t_sk(:,1).'*RN_i(:,3,1)...
      nx_k(1)/Lk(1)  ny_k(1)/Lk(1)  nz_k(1)/Lk(1)  1/2*t_sk(:,1).'*RN_i(:,1,2) 1/2*t_sk(:,1).'*RN_i(:,2,2) 1/2*t_sk(:,1).'*RN_i(:,3,2)...
      zeros(1,12)
   
      zeros(1,6)...
     -nx_k(2)/Lk(2) -ny_k(2)/Lk(2) -nz_k(2)/Lk(2)  1/2*t_sk(:,2).'*RN_i(:,1,2) 1/2*t_sk(:,2).'*RN_i(:,2,2) 1/2*t_sk(:,2).'*RN_i(:,3,2)...
      nx_k(2)/Lk(2)  ny_k(2)/Lk(2)  nz_k(2)/Lk(2)  1/2*t_sk(:,2).'*RN_i(:,1,3) 1/2*t_sk(:,2).'*RN_i(:,2,3) 1/2*t_sk(:,2).'*RN_i(:,3,3)...
      zeros(1,6)
   
      zeros(1,12)...
     -nx_k(3)/Lk(3) -ny_k(3)/Lk(3) -nz_k(3)/Lk(3)  1/2*t_sk(:,3).'*RN_i(:,1,3) 1/2*t_sk(:,3).'*RN_i(:,2,3) 1/2*t_sk(:,3).'*RN_i(:,3,3)...
      nx_k(3)/Lk(3)  ny_k(3)/Lk(3)  nz_k(3)/Lk(3)  1/2*t_sk(:,3).'*RN_i(:,1,4) 1/2*t_sk(:,3).'*RN_i(:,2,4) 1/2*t_sk(:,3).'*RN_i(:,3,4)
   
     -nx_k(4)/Lk(4) -ny_k(4)/Lk(4) -nz_k(4)/Lk(4)  1/2*t_sk(:,4).'*RN_i(:,1,4) 1/2*t_sk(:,4).'*RN_i(:,2,4) 1/2*t_sk(:,4).'*RN_i(:,3,4)... 
      zeros(1,12)...
      nx_k(4)/Lk(4)  ny_k(4)/Lk(4)  nz_k(4)/Lk(4)  1/2*t_sk(:,4).'*RN_i(:,1,1) 1/2*t_sk(:,4).'*RN_i(:,2,1) 1/2*t_sk(:,4).'*RN_i(:,3,1)]
  

% preallocation before looping (gauss point)
r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
wi=[1,1,1,1]; wj=[1,1,1,1];
k0=zeros(24); Km=k0; Kb=k0; Ks=k0; Kthtz=k0; Kbarthtz=k0
%{
% gauss meshing point for ilustration
[gs_y,gs_x] = meshgrid(-1:0.25:1)
gs=[reshape(gs_x,[],1) reshape(gs_y,[],1)]
%}

% looping for Bm Bb
for loop=1:size(gs,1)
  % xi & eta; get xi & eta coordinate-i from gauss point list
  s=gs(loop,1); t=gs(loop,2);
  
  % a_1 & a_2 (eq. 4); size=3x1; covariant base
  a_1=(dN_s(t)*x_i).'; a_2=(dN_t(s)*x_i).';
  
  % a (eq. 7) size=2x2; metric tensor
  a=[dot(a_1,a_1) dot(a_1,a_2);
    dot(a_2,a_1) dot(a_2,a_2)];
  
  % (eq.10) size=3x2; gabungan dari contra covariant vector of a_1 (size=3x1) & a_2 (size=3x1)
  a__=[a_1 a_2]/a; a__1=a__(:,1); a__2=a__(:,2);
  
  % dA(eq.9) root of determinant of metric tensor a, if it calculate on gauss point, it is equal to the part of area element
  dA=sqrt(det(a))
  
  % vector n (eq.5) size=3x1; normal vector unit
  n_=(cross(a_1,a_2)/sqrt(det(a)));
  
  % vector t1,t2,n (eq.13) k=unit vector k;
  k_=[0;0;1];
  if (n_==k_ | n_==-k_); t_1=[1;0;0]; else t_1=cross(n_,k_); end
  t_2=cross(n_,t_1);
  
  % C_superscript_0(eq.14) size=2x2; relation of differential calc between isoparametric and local coodrinate
  C__0=a__.'*[t_1 t_2];
  
  % dNi_x dNi_y(eq.27) size=1x4
  dNi_x= [dN_s(t); dN_t(s)].'*C__0(:,1);
  dNi_y= [dN_s(t); dN_t(s)].'*C__0(:,2);
  %{
  dNi_x=C__0(1,1)*dN_s(t)+C__0(2,1)*dN_t(s)
  dNi_y=C__0(1,2)*dN_s(t)+C__0(2,2)*dN_t(s)
  %}
  
    % dNi_x dNi_y(eq.27) size=1x4
  dPi_x= [dP_s(s,t); dP_t(s,t)].'*C__0(:,1);
  dPi_y= [dP_s(s,t); dP_t(s,t)].'*C__0(:,2);
  %{
  dNi_x=C__0(1,1)*dN_s(t)+C__0(2,1)*dN_t(s)
  dNi_y=C__0(1,2)*dN_s(t)+C__0(2,2)*dN_t(s)
  %}
  
  % Bm(eq.26) size=3x24
  Bm=[dNi_x(1)*t_1.' 0 0 0 dNi_x(2)*t_1.' 0 0 0 dNi_x(3)*t_1.' 0 0 0 dNi_x(4)*t_1.' 0 0 0
    dNi_y(1)*t_2.' 0 0 0 dNi_y(2)*t_2.' 0 0 0 dNi_y(3)*t_2.' 0 0 0 dNi_y(4)*t_2.' 0 0 0
    dNi_y(1)*t_1.'+dNi_x(1)*t_2.' 0 0 0 dNi_y(2)*t_1.'+dNi_x(2)*t_2.' 0 0 0 ...
    dNi_y(3)*t_1.'+dNi_x(3)*t_2.' 0 0 0 dNi_y(4)*t_1.'+dNi_x(4)*t_2.' 0 0 0];
  
  % dn_s dn_t(eq.33-a); size=1x3; differentiation of vector normal n corresponding to xi & eta using bilinear shape function
  dn_s=dN_s(t)*n_i.';
  dn_t=dN_t(s)*n_i.';
  
  % b_hat(eq.33-b); size=2x2;
  b_hat=[dn_t*a__2 -dn_t*a__1
    -dn_s*a__2 dn_s*a__1];
  
  % bc(eq.33-a); size=2x2;
  bc=b_hat*C__0;
  
  % Nbc(eq.31); size=4x2; gabungan Nbc1 size=4x1 dan Nbc2 size=4x1
  Nbc_i=[dN_s(t) ;dN_t(s)].'*bc;
  Nbc1_i=Nbc_i(:,1); Nbc2_i=Nbc_i(:,2);
  
  % V(eq.32); size=1x3x4; gabungan V_1i dan V_2i yang dihitung dari k=1:4 dengan RN_i pada setiap ujung node-k
  for k=1:4
    V_1i(:,:,k)=t_1.'*RN_i(:,:,k);
    V_2i(:,:,k)=t_2.'*RN_i(:,:,k);
  end
  
  % Bb_bheta(eq.26); size=3x24
  Bb_bt=[t_1.'*Nbc1_i(1) V_1i(:,:,1)*dNi_x(1)  t_1.'*Nbc1_i(2) V_1i(:,:,2)*dNi_x(2)  t_1.'*Nbc1_i(3) V_1i(:,:,3)*dNi_x(3)  t_1.'*Nbc1_i(4) V_1i(:,:,4)*dNi_x(4)
    t_2.'*Nbc2_i(1) V_2i(:,:,1)*dNi_y(1)  t_2.'*Nbc2_i(2) V_2i(:,:,2)*dNi_y(2)  t_2.'*Nbc2_i(3) V_2i(:,:,3)*dNi_y(3)  t_2.'*Nbc2_i(4) V_2i(:,:,4)*dNi_y(4)
    t_1.'*Nbc2_i(1)+t_2.'*Nbc1_i(1)  V_1i(:,:,1)*dNi_y(1)+V_2i(:,:,1)*dNi_x(1)  t_1.'*Nbc2_i(2)+t_2.'*Nbc1_i(2)  V_1i(:,:,2)*dNi_y(2)+V_2i(:,:,2)*dNi_x(2)...
    t_1.'*Nbc2_i(3)+t_2.'*Nbc1_i(3)  V_1i(:,:,3)*dNi_y(3)+V_2i(:,:,3)*dNi_x(3)  t_1.'*Nbc2_i(4)+t_2.'*Nbc1_i(4)  V_1i(:,:,4)*dNi_y(4)+V_2i(:,:,4)*dNi_x(4)];
  %{
% for i=1:4
%   ii=(i-1)*6+1:i*6;
% Bb_bt(:,ii)=[t_1.'*Nbc1_i(i)  V_1i(:,:,i)*dNi_x(i)
%              t_2.'*Nbc2_i(i)  V_2i(:,:,i)*dNi_y(i)
%              t_1.'*Nbc2_i(i)+t_2.'*Nbc1_i(i)  V_1i(:,:,i)*dNi_y(i)+V_2i(:,:,i)*dNi_x(i)];
% end
    %}
    
    Bb_dltbt=[
      t_1.'*t_sk(:,1)*dPi_x(1) t_1.'*t_sk(:,2)*dPi_x(2) t_1.'*t_sk(:,3)*dPi_x(3) t_1.'*t_sk(:,4)*dPi_x(4)
      t_2.'*t_sk(:,1)*dPi_y(1) t_2.'*t_sk(:,2)*dPi_y(2) t_2.'*t_sk(:,3)*dPi_y(3) t_2.'*t_sk(:,4)*dPi_y(4)
      t_1.'*t_sk(:,1)*dPi_y(1)+t_2.'*t_sk(:,1)*dPi_x(1) t_1.'*t_sk(:,2)*dPi_y(2)+t_2.'*t_sk(:,2)*dPi_x(2)...
      t_1.'*t_sk(:,3)*dPi_y(3)+t_2.'*t_sk(:,3)*dPi_x(3) t_1.'*t_sk(:,4)*dPi_y(4)+t_2.'*t_sk(:,4)*dPi_x(4)];
    
    Bb=Bb_bt+Bb_dltbt/A_dlt*A_u
    
    
    Bs_gm=C__0.'*Ngm(s,t)*A_gm;
    
    Bs=Bs_gm*A_phi/A_dlt*A_u
    
    
    Bx_thtz=[dNi_x(1)*n_e(1,:) dNi_x(2)*n_e(2,:) dNi_x(3)*n_e(3,:) dNi_x(4)*n_e(4,:)];
    Bx_thtz=[zeros(1,3) Bx_thtz(:,1:3) zeros(1,3) Bx_thtz(:,4:6) zeros(1,3) Bx_thtz(:,7:9) zeros(1,3) Bx_thtz(:,10:12) ]
    
    
    By_thtz=[dNi_y(1)*n_e(1,:) dNi_y(2)*n_e(2,:) dNi_y(3)*n_e(3,:) dNi_y(4)*n_e(4,:)];
    By_thtz=[zeros(1,3) By_thtz(:,1:3) zeros(1,3) By_thtz(:,4:6) zeros(1,3) By_thtz(:,7:9) zeros(1,3) By_thtz(:,10:12) ]
    
    Bbar_thtz=1/4*[
      2*(t_1(1)*dNi_y(1)-t_2(1)*dNi_x(1)) 2*(t_1(2)*dNi_y(1)-t_2(2)*dNi_x(1)) 2*(t_1(3)*dNi_y(1)-t_2(3)*dNi_x(1)) n_e(1,:)...
      2*(t_1(1)*dNi_y(2)-t_2(1)*dNi_x(2)) 2*(t_1(2)*dNi_y(2)-t_2(2)*dNi_x(2)) 2*(t_1(3)*dNi_y(2)-t_2(3)*dNi_x(2)) n_e(2,:)...
      2*(t_1(1)*dNi_y(3)-t_2(1)*dNi_x(3)) 2*(t_1(2)*dNi_y(3)-t_2(2)*dNi_x(3)) 2*(t_1(3)*dNi_y(3)-t_2(3)*dNi_x(3)) n_e(3,:)...
      2*(t_1(1)*dNi_y(4)-t_2(1)*dNi_x(4)) 2*(t_1(2)*dNi_y(4)-t_2(2)*dNi_x(4)) 2*(t_1(3)*dNi_y(4)-t_2(3)*dNi_x(4)) n_e(4,:)];

             
    alpha=E*h^3/12*10^-5
    alphabar=E*h/(2*(1+v))*10^-6
    Km=Km+Bm.'*Hm*Bm*dA;
    Kb=Kb+Bb.'*Hb*Bb*dA;
    Ks=Ks+Bs.'*Hs*Bs*dA;
    Kthtz=Kthtz+alpha*(Bx_thtz.'*Bx_thtz+By_thtz.'*By_thtz)*dA;
    Kbarthtz=Kbarthtz+alphabar*Bbar_thtz.'*Bbar_thtz*dA;
   
    %just for ilustration
    x_st(loop,:)=(N(s,t)*x_i).';
    n_st(loop,:)=n_
    t_1st(loop,:)=t_1
    t_2st(loop,:)=t_2
end
    K=Km+Kb+Ks+Kthtz+Kbarthtz  

scatter3(x_st(:,1),x_st(:,2),x_st(:,3),'.')
hold on
quiver3(x_i(:,1),x_i(:,2),x_i(:,3),n_e(:,1),n_e(:,2),n_e(:,3))
quiver3(x_st(:,1),x_st(:,2),x_st(:,3),n_st(:,1),n_st(:,2),n_st(:,3))
quiver3(x_st(:,1),x_st(:,2),x_st(:,3),t_1st(:,1),t_1st(:,2),t_1st(:,3))
quiver3(x_st(:,1),x_st(:,2),x_st(:,3),t_2st(:,1),t_2st(:,2),t_2st(:,3))
xp_i=[x_i; x_i(1,:)]
plot3(xp_i(:,1),xp_i(:,2),xp_i(:,3))
hold off
axis equal

