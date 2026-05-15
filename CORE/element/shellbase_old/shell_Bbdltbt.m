


function Bbdltbt_full=shell_Bbdltbt(t1_full,t2_full,C0_full,tsk)


% fun_dNs = @(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
% fun_dNt = @(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
fun_dPs = @(s,t) 1/2*[2*s.*(t-1) (1-t.^2) -2*s.*(t+1) -(1-t.^2)]; % first derrivative of quadratic shape function with respect to xi
fun_dPt = @(s,t) 1/2*[(s.^2-1) -2*t.*(s+1) (1-s.^2) 2*t.*(s-1)]; % first derrivative of quadratic shape function with respoect to eta


r=1/sqrt(3);
gs=[-r -r; r -r; r r; -r r];

Bbdltbt_full=zeros(3,4,4);
for loop=1:4
  
  s = gs(loop,1);
  t = gs(loop,2);
  
  C0 = C0_full(:,:,loop);
  t1 = t1_full(:,loop);
  t2 = t2_full(:,loop);
  
  dPs = fun_dPs(s,t).';
  dPt = fun_dPt(s,t).';
  
  dPx = [dPs dPt]*C0(:,1);
  dPy = [dPs dPt]*C0(:,2);

Bbdltbt=[
    t1.'*tsk(:,1)*dPx(1) ...
    t1.'*tsk(:,2)*dPx(2) ...
    t1.'*tsk(:,3)*dPx(3) ...
    t1.'*tsk(:,4)*dPx(4) 
    t2.'*tsk(:,1)*dPy(1) ...
    t2.'*tsk(:,2)*dPy(2) ...
    t2.'*tsk(:,3)*dPy(3) ...
    t2.'*tsk(:,4)*dPy(4)
    t1.'*tsk(:,1)*dPy(1)+t2.'*tsk(:,1)*dPx(1) ...
    t1.'*tsk(:,2)*dPy(2)+t2.'*tsk(:,2)*dPx(2) ...
    t1.'*tsk(:,3)*dPy(3)+t2.'*tsk(:,3)*dPx(3) ...
    t1.'*tsk(:,4)*dPy(4)+t2.'*tsk(:,4)*dPx(4)];
  
    Bbdltbt_full(:,:,loop)=Bbdltbt;
    
end
end

    
    