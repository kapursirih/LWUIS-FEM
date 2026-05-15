function [B,dA_recap] = B_BKWA24NS_AVG_R1(x_n,n_avg,mat,type_n,gs)
% Update:
% matriks B calculation are in separate script file
%
% Reference
% [1] 1Irwan Katili, Jean-Lousi Batoz, Imam Jauhari Maknun, Aziz Hamdouni (2015) the development of DKMQ plate bending element for thick to thin shell analysis based on Naghdi/Reissner/Mindlin Shell theory
% [2] Wawan Chendrawan (1996) (Thesis) formulasi dan evaluasi dinamik getaran beban elemen cangkang discrete kirchhoff mindlin quadrilateral 24 DOF (DKMQ24)
% notasi _ : underscript __: upperscript

% get material and scaling variable
% v=mat.v; kap=mat.kap; h=mat.h;
% Hm=mat.Hm; Hb=mat.Hb; Hs=mat.Hs;
% E=mat.E; Dm=mat.Dm; Db=mat.Db; Ds=mat.Ds;
% alpha=scaling.alpha; alphabar=scaling.alphabar;

% (shape function) - OK
% N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
% P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
Ngm=@(s,t) 1/2*[1-t 0 1+t 0; 0 1+s 0 1-s];

%preallocation
gs_edge=[-1 -1; 1 -1; 1 1; -1 1];
sz=zeros(3,size(gs_edge,1)); n_i=sz; n_e=sz.';
a_1_recap=sz;
% t_1=sz; t_2=sz;

%looping for vector normal n on edge point
for loop=1:size(gs_edge,1)
  
  % xi & eta; get xi & eta coordinate-i from gauss point list
  s=gs_edge(loop,1); t=gs_edge(loop,2);
  
  % a_1 & a_2 (eq. 4); size=3x1; covariant base
  a_1=(dN_s(t)*x_n).';
  a_2=(dN_t(s)*x_n).';
  
  % a (eq. 7) size=2x2; metric tensor
  a=[dot(a_1,a_1) dot(a_1,a_2);
    dot(a_2,a_1) dot(a_2,a_2)];
  
  % dA(eq.9) root of determinant of metric tensor a, if it calculate on gauss point, it is equal to the part of area element
  dA=sqrt(det(a));
  
  % vector n_edge (eq.5) size=3x1; normal vector unit on edge (node)
  n_i(:,loop)=cross(a_1,a_2)/dA;
  
  % vector n_edge (different style)
  n_e(loop,:)=n_i(:,loop).';
  a_1_recap(:,loop)=a_1;
  
end

% vector t_1 and t_2
switch type_n
  case 0; [t_1_recap,t_2__recap]=func_vec_t_V0(n_i);
  case 1; [t_1_recap,t_2__recap]=func_vec_t_V1(n_i);
  case 2; [t_1_recap,t_2__recap]=func_vec_t_V2(n_i,a_1_recap);
  case '0i'; [t_1_recap,t_2__recap]=func_vec_t_V0i(n_i);
  case '0j'; [t_1_recap,t_2__recap]=func_vec_t_V0j(n_i);
  case '0k'; [t_1_recap,t_2__recap]=func_vec_t_V0k(n_i);      
end

% matrix RN
RN_i=zeros(3,3,size(gs_edge,1)); sz=zeros(1,size(gs_edge,1));
RN_i(:,1,:)=[sz ;-n_avg(3,:); n_avg(2,:)];
RN_i(:,2,:) =[n_avg(3,:); sz; -n_avg(1,:)];
RN_i(:,3,:)=[-n_avg(2,:); n_avg(1,:); sz];

% x_ji
i=[1 2 3 4]; j=[2 3 4 1]; % k=[5 6 7 8];
x_ji=x_n(j,:)-x_n(i,:);

% Lk; Length of the element's side
Lk=vecnorm(x_ji,2,2);

%t_sk (eq.22)
t_sk=(x_ji./Lk).';

% normal vector on mid of k side (slide MITC pg 20)
n_k=1/2*(n_avg(:,i)+n_avg(:,j));
nx_k=n_k(1,:); ny_k=n_k(2,:); nz_k=n_k(3,:);

% A_gamma(eq.38) size=4x4
A_gm=1/2*diag([Lk(1) Lk(2) -Lk(3) -Lk(4)]);

% A_delta(eq.60) size=4x4
A_dlt=-2/3*diag(1);

% A_u(eq.58 & 59)
A_u=[
  -nx_k(1)/Lk(1) -ny_k(1)/Lk(1) -nz_k(1)/Lk(1)  1/2*t_sk(:,1).'*RN_i(:,1,1) 1/2*t_sk(:,1).'*RN_i(:,2,1) 1/2*t_sk(:,1).'*RN_i(:,3,1)...
  nx_k(1)/Lk(1)  ny_k(1)/Lk(1)  nz_k(1)/Lk(1)  1/2*t_sk(:,1).'*RN_i(:,1,2) 1/2*t_sk(:,1).'*RN_i(:,2,2) 1/2*t_sk(:,1).'*RN_i(:,3,2)...
  zeros(1,12)
  
  zeros(1,6)...
  -nx_k(2)/Lk(2) -ny_k(2)/Lk(2) -nz_k(2)/Lk(2)  1/2*t_sk(:,2).'*RN_i(:,1,2) 1/2*t_sk(:,2).'*RN_i(:,2,2) 1/2*t_sk(:,2).'*RN_i(:,3,2)...
  nx_k(2)/Lk(2)  ny_k(2)/Lk(2)  nz_k(2)/Lk(2)  1/2*t_sk(:,2).'*RN_i(:,1,3) 1/2*t_sk(:,2).'*RN_i(:,2,3) 1/2*t_sk(:,2).'*RN_i(:,3,3) ...
  zeros(1,6)
  
  zeros(1,12)...
  -nx_k(3)/Lk(3) -ny_k(3)/Lk(3) -nz_k(3)/Lk(3)  1/2*t_sk(:,3).'*RN_i(:,1,3) 1/2*t_sk(:,3).'*RN_i(:,2,3) 1/2*t_sk(:,3).'*RN_i(:,3,3)...
  nx_k(3)/Lk(3)  ny_k(3)/Lk(3)  nz_k(3)/Lk(3)  1/2*t_sk(:,3).'*RN_i(:,1,4) 1/2*t_sk(:,3).'*RN_i(:,2,4) 1/2*t_sk(:,3).'*RN_i(:,3,4)
  
  nx_k(4)/Lk(4)  ny_k(4)/Lk(4)  nz_k(4)/Lk(4)  1/2*t_sk(:,4).'*RN_i(:,1,1) 1/2*t_sk(:,4).'*RN_i(:,2,1) 1/2*t_sk(:,4).'*RN_i(:,3,1)...
  zeros(1,12)...
  -nx_k(4)/Lk(4) -ny_k(4)/Lk(4) -nz_k(4)/Lk(4)  1/2*t_sk(:,4).'*RN_i(:,1,4) 1/2*t_sk(:,4).'*RN_i(:,2,4) 1/2*t_sk(:,4).'*RN_i(:,3,4)];


% preallocation before looping (gauss point)
% r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];
% k0=zeros(5*size(gs,1));
% Km=k0; Kb=k0; Ks=k0;
% Kthtz=k0; Kbarthtz=k0;
% fn=zeros(5,size(gs,1));
n_recap=zeros(3,size(gs,1));
a_1_recap=zeros(3,size(gs,1));
a__recap=zeros(3,2,size(gs,1));
dA_recap=zeros(1,size(gs,1));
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
  a_1=(dN_s(t)*x_n).';
  a_2=(dN_t(s)*x_n).';
  
  % a (eq. 7) size=2x2; metric tensor
  a=[dot(a_1,a_1) dot(a_1,a_2);
    dot(a_2,a_1) dot(a_2,a_2)];
  
  % (eq.10) size=3x2; gabungan dari contra covariant vector of a_1 (size=3x1) & a_2 (size=3x1)
  a__=[a_1 a_2]/a;
  %   a__1=a__(:,1); a__2=a__(:,2);
  
  % dA(eq.9) root of determinant of metric tensor a, if it calculate on gauss point, it is equal to the part of area element
  dA=sqrt(det(a));
  
  % vector n (eq.5) size=3x1; normal vector unit
  n_=(cross(a_1,a_2)/sqrt(det(a)));
  
  % recap variable
  n_recap(:,loop)=n_;
  a__recap(:,:,loop)=a__;
  a_1_recap(:,loop)=a_1;
  dA_recap(:,loop)=dA;
end

% vector t_1 and t_2
switch type_n
  case 0; [t_1_recap,t_2__recap]=func_vec_t_V0(n_recap);
  case 1; [t_1_recap,t_2__recap]=func_vec_t_V1(n_recap);
  case 2; [t_1_recap,t_2__recap]=func_vec_t_V2(n_recap,a_1_recap);
  case '0i'; [t_1_recap,t_2__recap]=func_vec_t_V0i(n_recap);
  case '0j'; [t_1_recap,t_2__recap]=func_vec_t_V0j(n_recap);
  case '0k'; [t_1_recap,t_2__recap]=func_vec_t_V0k(n_recap);     
end


%preallocation
ndof=6;
Bm_recap=zeros(3,ndof*4,4);
%   Bb_recap=zeros(3,ndof*4,4);
%   Bs_recap=zeros(2,ndof*4,4);
Bb_u_recap=zeros(3,ndof*4,4);
Bb_us_recap=zeros(3,ndof*4,4);
Bb_dlt_recap=zeros(3,4);
Bs_u_recap=zeros(2,ndof*4,4);
Bs_dlt_recap=zeros(2,4,4);
Bbar_thtz_recap=zeros(1,ndof*4);
Bx_thtz_recap=zeros(1,ndof*4);
By_thtz_recap=zeros(1,ndof*4);

for loop=1:size(gs,1)
  s=gs(loop,1); t=gs(loop,2);
  t_1=t_1_recap(:,loop);
  t_2=t_2__recap(:,loop);
  a__=a__recap(:,:,loop); 
%   a__1=a__(:,1); a__2=a__(:,2);
%   dA=dA_recap(:,loop);
  
  
  % C_superscript_0(eq.14) size=2x2; relation of differential calc between isoparametric and local coodrinate
  C__0=a__.'*[t_1 t_2];
  
  % dNi_x dNi_y(eq.27) size=1x4
  dNi_x= [dN_s(t); dN_t(s)].'*C__0(:,1);
  dNi_y= [dN_s(t); dN_t(s)].'*C__0(:,2);
  %{
  dNi_x=C__0(1,1)*dN_s(t)+C__0(2,1)*dN_t(s)
  dNi_y=C__0(1,2)*dN_s(t)+C__0(2,2)*dN_t(s)
  %}
  
  % dPi_x dPi_y(eq.35) size=1x4
  dPi_x= [dP_s(s,t); dP_t(s,t)].'*C__0(:,1);
  dPi_y= [dP_s(s,t); dP_t(s,t)].'*C__0(:,2);
  %{
  dNi_x=C__0(1,1)*dN_s(t)+C__0(2,1)*dN_t(s)
  dNi_y=C__0(1,2)*dN_s(t)+C__0(2,2)*dN_t(s)
  %}
  
  % Bm(eq.26) size=3x24
  Bm=[dNi_x(1)*t_1.' dNi_x(2)*t_1.' dNi_x(3)*t_1.' dNi_x(4)*t_1.'
    dNi_y(1)*t_2.' dNi_y(2)*t_2.' dNi_y(3)*t_2.' dNi_y(4)*t_2.'
    dNi_y(1)*t_1.'+dNi_x(1)*t_2.' dNi_y(2)*t_1.'+dNi_x(2)*t_2.' ...
    dNi_y(3)*t_1.'+dNi_x(3)*t_2.' dNi_y(4)*t_1.'+dNi_x(4)*t_2.'];
  Bm=[Bm(:,1:3) zeros(3) Bm(:,4:6) zeros(3) Bm(:,7:9) zeros(3) Bm(:,10:12) zeros(3)];
  
  % dn_s dn_t(eq.33); size=1x3; differentiation of vector normal n corresponding to xi & eta using bilinear shape function
  dn_s=dN_s(t)*n_avg.';
  dn_t=dN_t(s)*n_avg.';

    dn_x=[dn_s.' dn_t.']*C__0(:,1);
  dn_y=[dn_s.' dn_t.']*C__0(:,2);
  
  
  % b_hat(eq.33-b); size=2x2;
%   b_hat=[dn_t*a__2 -dn_t*a__1
%     -dn_s*a__2 dn_s*a__1];
  
  % bc(eq.33-a); size=2x2;
%   bc=b_hat*C__0;
  
  % Nbc(eq.31); size=4x2; gabungan Nbc1 size=4x1 dan Nbc2 size=4x1
%   Nbc_i=[dN_s(t) ;dN_t(s)].'*bc;
%   Nbc1_i=Nbc_i(:,1); Nbc2_i=Nbc_i(:,2);
  
  % V(eq.32); size=1x3x4; gabungan V_1i dan V_2i yang dihitung dari k=1:4 dengan RN_i pada setiap ujung node-k
  V_1i=zeros(1,3,4); V_2i=zeros(1,3,4);
  for k=1:4
    V_1i(:,:,k)=t_1.'*RN_i(:,:,k);
    V_2i(:,:,k)=t_2.'*RN_i(:,:,k);
  end
    B_thtz=0.5*[t_2.'*dNi_x(1)-t_1.'*dNi_y(1) t_2.'*dNi_x(2)-t_1.'*dNi_y(2) t_2.'*dNi_x(3)-t_1.'*dNi_y(3) t_2.'*dNi_x(4)-t_1.'*dNi_y(4)];
  rr=-t_1.'*dn_x;
%   ss=-t_1.'*dn_y; 
  ss=-t_2.'*dn_x;
  tt=-t_2.'*dn_y;
  % Bb_bheta(eq.30); size=3x24
  Bb_bt=[
    -ss*B_thtz(1:3) V_1i(:,:,1)*dNi_x(1) -ss*B_thtz(4:6) V_1i(:,:,2)*dNi_x(2) -ss*B_thtz(7:9) V_1i(:,:,3)*dNi_x(3) -ss*B_thtz(10:12) V_1i(:,:,4)*dNi_x(4)
     ss*B_thtz(1:3) V_2i(:,:,1)*dNi_y(1)  ss*B_thtz(4:6) V_2i(:,:,2)*dNi_y(2)  ss*B_thtz(7:9) V_2i(:,:,3)*dNi_y(3)  ss*B_thtz(10:12) V_2i(:,:,4)*dNi_y(4)
    (rr-tt)*B_thtz(1:3)  V_1i(:,:,1)*dNi_y(1)+V_2i(:,:,1)*dNi_x(1)  (rr-tt)*B_thtz(4:6)  V_1i(:,:,2)*dNi_y(2)+V_2i(:,:,2)*dNi_x(2)...
    (rr-tt)*B_thtz(7:9)  V_1i(:,:,3)*dNi_y(3)+V_2i(:,:,3)*dNi_x(3)  (rr-tt)*B_thtz(10:12)  V_1i(:,:,4)*dNi_y(4)+V_2i(:,:,4)*dNi_x(4)];
  Bb_u=Bb_bt;
  
  Bb_us=[
    -ss*B_thtz(1:3) 0 0 0 -ss*B_thtz(4:6) 0 0 0 -ss*B_thtz(7:9) 0 0 0 -ss*B_thtz(10:12) 0 0 0 
     ss*B_thtz(1:3) 0 0 0  ss*B_thtz(4:6) 0 0 0  ss*B_thtz(7:9) 0 0 0  ss*B_thtz(10:12) 0 0 0
    (rr-tt)*B_thtz(1:3) 0 0 0 (rr-tt)*B_thtz(4:6) 0 0 0 (rr-tt)*B_thtz(7:9) 0 0 0 (rr-tt)*B_thtz(10:12) 0 0 0];  

  % Bb_delta_bheta (eq.34)
  Bb_dltbt=[
    t_1.'*t_sk(:,1)*dPi_x(1) t_1.'*t_sk(:,2)*dPi_x(2) t_1.'*t_sk(:,3)*dPi_x(3) t_1.'*t_sk(:,4)*dPi_x(4)
    t_2.'*t_sk(:,1)*dPi_y(1) t_2.'*t_sk(:,2)*dPi_y(2) t_2.'*t_sk(:,3)*dPi_y(3) t_2.'*t_sk(:,4)*dPi_y(4)
    t_1.'*t_sk(:,1)*dPi_y(1)+t_2.'*t_sk(:,1)*dPi_x(1) t_1.'*t_sk(:,2)*dPi_y(2)+t_2.'*t_sk(:,2)*dPi_x(2)...
    t_1.'*t_sk(:,3)*dPi_y(3)+t_2.'*t_sk(:,3)*dPi_x(3) t_1.'*t_sk(:,4)*dPi_y(4)+t_2.'*t_sk(:,4)*dPi_x(4)];
  Bb_dlt=Bb_dltbt;
  
  
  % Bs_gamma (eq.39)
  Bs_gm=C__0.'*Ngm(s,t)*A_gm;
  Bs_u=Bs_gm*A_u;
  Bs_dlt=Bs_gm*A_dlt;
  
  % fictive stiffness By_theta_z
  Bx_thtz=[dNi_x(1)*n_e(1,:) dNi_x(2)*n_e(2,:) dNi_x(3)*n_e(3,:) dNi_x(4)*n_e(4,:)];
  Bx_thtz=[zeros(1,3) Bx_thtz(:,1:3) zeros(1,3) Bx_thtz(:,4:6) zeros(1,3) Bx_thtz(:,7:9) zeros(1,3) Bx_thtz(:,10:12)];
  %{
%     Bx_thtz=C__0(:,1).'*[
%       dNi_s(1)*n_e(1,:) dNi_s(2)*n_e(2,:) dNi_s(3)*n_e(3,:) dNi_s(4)*n_e(4,:)
%       dNi_t(1)*n_e(1,:) dNi_t(2)*n_e(2,:) dNi_t(3)*n_e(3,:) dNi_t(4)*n_e(4,:)];
  %}
  
  % fictive stiffness By_theta_z
  By_thtz=[dNi_y(1)*n_e(1,:) dNi_y(2)*n_e(2,:) dNi_y(3)*n_e(3,:) dNi_y(4)*n_e(4,:)];
  By_thtz=[zeros(1,3) By_thtz(:,1:3) zeros(1,3) By_thtz(:,4:6) zeros(1,3) By_thtz(:,7:9) zeros(1,3) By_thtz(:,10:12)];
  %{
    %     By_thtz=C__0(:,2).'*[
%       dNi_s(1)*n_e(1,:) dNi_s(2)*n_e(2,:) dNi_s(3)*n_e(3,:) dNi_s(4)*n_e(4,:)
%       dNi_t(1)*n_e(1,:) dNi_t(2)*n_e(2,:) dNi_t(3)*n_e(3,:) dNi_t(4)*n_e(4,:)];
  %}
  
  % macneal stiffness
  Bbar_thtz=1/4*[
    2*(t_1(1)*dNi_y(1)-t_2(1)*dNi_x(1)) 2*(t_1(2)*dNi_y(1)-t_2(2)*dNi_x(1)) 2*(t_1(3)*dNi_y(1)-t_2(3)*dNi_x(1)) n_e(1,:)...
    2*(t_1(1)*dNi_y(2)-t_2(1)*dNi_x(2)) 2*(t_1(2)*dNi_y(2)-t_2(2)*dNi_x(2)) 2*(t_1(3)*dNi_y(2)-t_2(3)*dNi_x(2)) n_e(2,:)...
    2*(t_1(1)*dNi_y(3)-t_2(1)*dNi_x(3)) 2*(t_1(2)*dNi_y(3)-t_2(2)*dNi_x(3)) 2*(t_1(3)*dNi_y(3)-t_2(3)*dNi_x(3)) n_e(3,:)...
    2*(t_1(1)*dNi_y(4)-t_2(1)*dNi_x(4)) 2*(t_1(2)*dNi_y(4)-t_2(2)*dNi_x(4)) 2*(t_1(3)*dNi_y(4)-t_2(3)*dNi_x(4)) n_e(4,:)];
  
  %recap
  Bm_recap(:,:,loop)=Bm;
  Bb_u_recap(:,:,loop)=Bb_u;
  Bb_us_recap(:,:,loop)=Bb_us;
  Bb_dlt_recap(:,:,loop)=Bb_dlt;
  Bs_u_recap(:,:,loop)=Bs_u;
  Bs_dlt_recap(:,:,loop)=Bs_dlt;
  Bx_thtz_recap(:,:,loop)=Bx_thtz;
  By_thtz_recap(:,:,loop)=By_thtz;
  Bbar_thtz_recap(:,:,loop)=Bbar_thtz;
end


B.Bm_recap=Bm_recap;
B.Bb_u_recap=Bb_u_recap;
B.Bb_us_recap=Bb_us_recap;
B.Bb_dlt_recap=Bb_dlt_recap;
B.Bs_u_recap=Bs_u_recap;
B.Bs_dlt_recap=Bs_dlt_recap;
B.Bx_thtz_recap=Bx_thtz_recap;
B.By_thtz_recap=By_thtz_recap;
B.Bbar_thtz_recap=Bbar_thtz_recap;

end



