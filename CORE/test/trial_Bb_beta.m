%% shape function
N=@(s,t) 1/4*[(1-s).*(1-t) (1+s).*(1-t) (1+s).*(1+t) (1-s).*(1+t)]; % linear shape function (table 1)
P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
Ngm=@(s,t) 1/2*[1-t 0 1+t 0; 0 1+s 0 1-s];


% input C0 dPi_x dPi_y

for loop=1:size(gs,1)
  s=gs(loop,1); t=gs(loop,2);
  t_1=t_1_recap(:,loop);
  t_2=t_2__recap(:,loop);
  a__=a__recap(:,:,loop);
  %   dA=dA_recap(:,loop);
  

  % dPi_x dPi_y(eq.35) size=1x4
  dPi_x= [dP_s(s,t); dP_t(s,t)].'*C__0(:,1);
  dPi_y= [dP_s(s,t); dP_t(s,t)].'*C__0(:,2);

 


  % Bb_delta_bheta (eq.34)
  Bb_dltbt=[
    t_1.'*t_sk(:,1)*dPi_x(1) t_1.'*t_sk(:,2)*dPi_x(2) t_1.'*t_sk(:,3)*dPi_x(3) t_1.'*t_sk(:,4)*dPi_x(4)
    t_2.'*t_sk(:,1)*dPi_y(1) t_2.'*t_sk(:,2)*dPi_y(2) t_2.'*t_sk(:,3)*dPi_y(3) t_2.'*t_sk(:,4)*dPi_y(4)
    t_1.'*t_sk(:,1)*dPi_y(1)+t_2.'*t_sk(:,1)*dPi_x(1) t_1.'*t_sk(:,2)*dPi_y(2)+t_2.'*t_sk(:,2)*dPi_x(2)...
    t_1.'*t_sk(:,3)*dPi_y(3)+t_2.'*t_sk(:,3)*dPi_x(3) t_1.'*t_sk(:,4)*dPi_y(4)+t_2.'*t_sk(:,4)*dPi_x(4)];
  Bb_dlt=Bb_dltbt;

end