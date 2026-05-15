function [Bm]=func_Bm(xi,et,t1,t2,C0)
% element fomulation follow BKWH24 paper 

dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta

  % dNi_x dNi_y(eq.27) size=1x4
  dNi_x= [dN_s(et); dN_t(xi)].'*C0(:,1);
  dNi_y= [dN_s(et); dN_t(xi)].'*C0(:,2);

  % Bm(eq.26) size=3x24
  Bm=[dNi_x(1)*t1.' dNi_x(2)*t1.' dNi_x(3)*t1.' dNi_x(4)*t1.'
    dNi_y(1)*t2.' dNi_y(2)*t2.' dNi_y(3)*t2.' dNi_y(4)*t2.'
    dNi_y(1)*t1.'+dNi_x(1)*t2.' dNi_y(2)*t1.'+dNi_x(2)*t2.' ...
    dNi_y(3)*t1.'+dNi_x(3)*t2.' dNi_y(4)*t1.'+dNi_x(4)*t2.'];
  Bm=[Bm(:,1:3) zeros(3) Bm(:,4:6) zeros(3) Bm(:,7:9) zeros(3) Bm(:,10:12) zeros(3)];

end