function Bbdlt=func_Bbdlt(xi,et,t1,t2,C0,tsk)


dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta


  % dPi_x dPi_y(eq.35) size=1x4
  dPi_x= [dP_s(xi,et); dP_t(xi,et)].'*C0(:,1);
  dPi_y= [dP_s(xi,et); dP_t(xi,et)].'*C0(:,2);


  % Bb_delta_bheta (eq.34)
  Bbdlt=[
    t1.'*tsk(:,1)*dPi_x(1) t1.'*tsk(:,2)*dPi_x(2) t1.'*tsk(:,3)*dPi_x(3) t1.'*tsk(:,4)*dPi_x(4)
    t2.'*tsk(:,1)*dPi_y(1) t2.'*tsk(:,2)*dPi_y(2) t2.'*tsk(:,3)*dPi_y(3) t2.'*tsk(:,4)*dPi_y(4)
    t1.'*tsk(:,1)*dPi_y(1)+t2.'*tsk(:,1)*dPi_x(1) t1.'*tsk(:,2)*dPi_y(2)+t2.'*tsk(:,2)*dPi_x(2)...
    t1.'*tsk(:,3)*dPi_y(3)+t2.'*tsk(:,3)*dPi_x(3) t1.'*tsk(:,4)*dPi_y(4)+t2.'*tsk(:,4)*dPi_x(4)];

end