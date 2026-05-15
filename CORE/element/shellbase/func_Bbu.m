function Bbu=func_Bbu(xi,et,t1,t2,C0,nn,RNi)

dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta

  % dn_s dn_t(eq.33); size=1x3; differentiation of vector normal n corresponding to xi & eta using bilinear shape function
  dn_s=dN_s(et)*nn.';
  dn_t=dN_t(xi)*nn.';

  dn_x=[dn_s.' dn_t.']*C0(:,1);
  dn_y=[dn_s.' dn_t.']*C0(:,2);


    % V(eq.32); size=1x3x4; gabungan V_1i dan V_2i yang dihitung dari k=1:4 dengan RN_i pada setiap ujung node-k
  V_1i=zeros(1,3,4); V_2i=zeros(1,3,4);
  for k=1:4
    V_1i(:,:,k)=t1.'*RNi(:,:,k);
    V_2i(:,:,k)=t2.'*RNi(:,:,k);
  end

  % dNi_x dNi_y(eq.27) size=1x4
  dNi_x= [dN_s(et); dN_t(xi)].'*C0(:,1);
  dNi_y= [dN_s(et); dN_t(xi)].'*C0(:,2);


    B_thtz=0.5*[t2.'*dNi_x(1)-t1.'*dNi_y(1) t2.'*dNi_x(2)-t1.'*dNi_y(2) t2.'*dNi_x(3)-t1.'*dNi_y(3) t2.'*dNi_x(4)-t1.'*dNi_y(4)];

  rr=-t1.'*dn_x;
  ss1=-t1.'*dn_y; 
  ss2=-t2.'*dn_x;
  % ss=(ss1+ss2)/2;
  ss=ss2;
  tt=-t2.'*dn_y;

    % dNi_x dNi_y(eq.27) size=1x4
  dNi_x= [dN_s(et); dN_t(xi)].'*C0(:,1);
  dNi_y= [dN_s(et); dN_t(xi)].'*C0(:,2);






  Bb_bt=[
    0 0 0 V_1i(:,:,1)*dNi_x(1) ...
    0 0 0 V_1i(:,:,2)*dNi_x(2) ...
    0 0 0 V_1i(:,:,3)*dNi_x(3) ... 
    0 0 0 V_1i(:,:,4)*dNi_x(4)
    0 0 0 V_2i(:,:,1)*dNi_y(1) ... 
    0 0 0 V_2i(:,:,2)*dNi_y(2) ...
    0 0 0 V_2i(:,:,3)*dNi_y(3) ...
    0 0 0 V_2i(:,:,4)*dNi_y(4)

    0 0 0 V_1i(:,:,1)*dNi_y(1)+V_2i(:,:,1)*dNi_x(1) ...
    0 0 0 V_1i(:,:,2)*dNi_y(2)+V_2i(:,:,2)*dNi_x(2) ...
    0 0 0 V_1i(:,:,3)*dNi_y(3)+V_2i(:,:,3)*dNi_x(3) ...
    0 0 0 V_1i(:,:,4)*dNi_y(4)+V_2i(:,:,4)*dNi_x(4)];

  Bb_rst=[
    -ss*B_thtz(1:3)   0 0 0 ...
    -ss*B_thtz(4:6)   0 0 0 ...
    -ss*B_thtz(7:9)   0 0 0 ...
    -ss*B_thtz(10:12) 0 0 0
    ss*B_thtz(1:3)   0 0 0   ...
    ss*B_thtz(4:6)   0 0 0   ...
    ss*B_thtz(7:9)   0 0 0   ...
    ss*B_thtz(10:12) 0 0 0
    (rr-tt)*B_thtz(1:3)   0 0 0 ...
    (rr-tt)*B_thtz(4:6)   0 0 0 ...
    (rr-tt)*B_thtz(7:9)   0 0 0 ...
    (rr-tt)*B_thtz(10:12) 0 0 0];

  Bbu=Bb_bt+Bb_rst;