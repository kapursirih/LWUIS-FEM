  function Bm_full=shell_Bm(t1_full,t2_full,C0_full)


fun_dNs=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
fun_dNt=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta

r=1/sqrt(3);
gs=[-r -r; r -r; r r; -r r];
Bm_full=zeros(3,24,4);
for loop=1:4
  
  s = gs(loop,1);
  t = gs(loop,2);
  
  C0 = C0_full(:,:,loop);
  t1 = t1_full(:,loop);
  t2 = t2_full(:,loop);
  
  dNs = fun_dNs(t).';
  dNt = fun_dNt(s).';
  
  dNx = [dNs dNt]*C0(:,1);
  dNy = [dNs dNt]*C0(:,2);

Bm=[
    dNx(1)*t1.' 0 0 0 ...
    dNx(2)*t1.' 0 0 0 ...
    dNx(3)*t1.' 0 0 0 ...
    dNx(4)*t1.' 0 0 0
    dNy(1)*t2.' 0 0 0 ...
    dNy(2)*t2.' 0 0 0 ...
    dNy(3)*t2.' 0 0 0 ...
    dNy(4)*t2.' 0 0 0
    dNy(1)*t1.'+dNx(1)*t2.' 0 0 0 ...
    dNy(2)*t1.'+dNx(2)*t2.' 0 0 0 ...
    dNy(3)*t1.'+dNx(3)*t2.' 0 0 0 ...
    dNy(4)*t1.'+dNx(4)*t2.' 0 0 0];
  
  Bm_full(:,:,loop)=Bm;
end