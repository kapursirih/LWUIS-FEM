


function Bbrst_full=shell_Bbrst(t1_full,t2_full,n_corner_full,C0_full)


fun_dNs=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
fun_dNt=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta

r=1/sqrt(3);
gs=[-r -r; r -r; r r; -r r];

Bbrst_full=zeros(3,24,4);
for loop=1:4
  
  s = gs(loop,1);
  t = gs(loop,2);
  
  C0 = C0_full(:,:,loop);
  t1 = t1_full(:,loop);
  t2 = t2_full(:,loop);
  n = n_corner_full(:,loop);
  
  dNs = fun_dNs(t).';
  dNt = fun_dNt(s).';
  
  dNx = [dNs dNt]*C0(:,1);
  dNy = [dNs dNt]*C0(:,2);
  
  dns=n_corner_full*dNs;
  dnt=n_corner_full*dNt;
  
  dnx=[dns dnt]*C0(:,1);
  dny=[dns dnt]*C0(:,2);
  
  rr = -t1.'*dnx;
  ss1 = -t1.'*dny;
  ss2 = -t2.'*dnx;
  ss = ss2;
  tt = -t2.'*dny;
  
%   rr=0;
%   ss=0;
%   tt=0;
  
  
  B_tz = 0.5*[
    t2.'*dNx(1)-t1.'*dNy(1) 0 0 0 ...
    t2.'*dNx(2)-t1.'*dNy(2) 0 0 0 ...
    t2.'*dNx(3)-t1.'*dNy(3) 0 0 0 ...
    t2.'*dNx(4)-t1.'*dNy(4) 0 0 0];
  
  Bbrst=[
    -ss*B_tz
    ss*B_tz
    (rr-tt)*B_tz];
  
  Bbrst_full(:,:,loop)=Bbrst;
  
end

end