function Bbu=func_Bbu(xi,et,t1,t2,C0,tsk,nn,RNi,Au,Adlt)

dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta

% dn_s dn_t(eq.33); size=1x3; differentiation of vector normal n corresponding to xi & eta using bilinear shape function
dn_s=dN_s(et)*nn.';
dn_t=dN_t(xi)*nn.';

% b_hat(eq.33-b); size=2x2;
b_hat=[dn_t*a__2 -dn_t*a__1
    -dn_s*a__2 dn_s*a__1];

% bc(eq.33-a); size=2x2;
bc=b_hat*C0;

% dNi_x dNi_y(eq.27) size=1x4
dNi_x= [dN_s(et); dN_t(xi)].'*C0(:,1);
dNi_y= [dN_s(et); dN_t(xi)].'*C0(:,2);

% Nbc(eq.31); size=4x2; gabungan Nbc1 size=4x1 dan Nbc2 size=4x1
Nbc_i=[dN_s(t) ;dN_t(s)].'*bc;
Nbc1_i=Nbc_i(:,1); Nbc2_i=Nbc_i(:,2);

% V(eq.32); size=1x3x4; gabungan V_1i dan V_2i yang dihitung dari k=1:4 dengan RN_i pada setiap ujung node-k
V_1i=zeros(1,3,4); V_2i=zeros(1,3,4);
for k=1:4
    V_1i(:,:,k)=t1.'*RNi(:,:,k);
    V_2i(:,:,k)=t2.'*RNi(:,:,k);
end

% Bb_bheta(eq.30); size=3x24
Bbbt=[
    t1.'*Nbc1_i(1) V_1i(:,:,1)*dNi_x(1) ...
    t1.'*Nbc1_i(2) V_1i(:,:,2)*dNi_x(2) ...
    t1.'*Nbc1_i(3) V_1i(:,:,3)*dNi_x(3) ...
    t1.'*Nbc1_i(4) V_1i(:,:,4)*dNi_x(4)

    t2.'*Nbc2_i(1) V_2i(:,:,1)*dNi_y(1) ...
    t2.'*Nbc2_i(2) V_2i(:,:,2)*dNi_y(2) ...
    t2.'*Nbc2_i(3) V_2i(:,:,3)*dNi_y(3) ...
    t2.'*Nbc2_i(4) V_2i(:,:,4)*dNi_y(4)

    t1.'*Nbc2_i(1)+t2.'*Nbc1_i(1)  V_1i(:,:,1)*dNi_y(1)+V_2i(:,:,1)*dNi_x(1) ...
    t1.'*Nbc2_i(2)+t2.'*Nbc1_i(2)  V_1i(:,:,2)*dNi_y(2)+V_2i(:,:,2)*dNi_x(2) ...
    t1.'*Nbc2_i(3)+t2.'*Nbc1_i(3)  V_1i(:,:,3)*dNi_y(3)+V_2i(:,:,3)*dNi_x(3) ...
    t1.'*Nbc2_i(4)+t2.'*Nbc1_i(4)  V_1i(:,:,4)*dNi_y(4)+V_2i(:,:,4)*dNi_x(4)];

% Bb_delta_bheta (eq.34)
Bbdlt=[
    t1.'*tsk(:,1)*dPi_x(1) t1.'*tsk(:,2)*dPi_x(2) t1.'*tsk(:,3)*dPi_x(3) t1.'*tsk(:,4)*dPi_x(4)
    t2.'*tsk(:,1)*dPi_y(1) t2.'*tsk(:,2)*dPi_y(2) t2.'*tsk(:,3)*dPi_y(3) t2.'*tsk(:,4)*dPi_y(4)
    t1.'*tsk(:,1)*dPi_y(1)+t2.'*tsk(:,1)*dPi_x(1) t1.'*tsk(:,2)*dPi_y(2)+t2.'*tsk(:,2)*dPi_x(2)...
    t1.'*tsk(:,3)*dPi_y(3)+t2.'*tsk(:,3)*dPi_x(3) t1.'*tsk(:,4)*dPi_y(4)+t2.'*tsk(:,4)*dPi_x(4)];

%Bb bending strain rigidity
Bbu=Bbbt+Bbdlt/Adlt*Au;