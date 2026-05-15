  


function Bbbt_full=shell_Bbbt(t1_full,t2_full,C0_full,RN_full)


fun_dNs=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
fun_dNt=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta

r=1/sqrt(3);
gs=[-r -r; r -r; r r; -r r];

Bbbt_full=zeros(3,24,4);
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
  
  V1=zeros(3,4);
  V2=zeros(3,4);
  for k=1:4
    RN = RN_full(:,:,k);
    V1(:,k) = t1.'*RN;
    V2(:,k) = t2.'*RN;
  end
  

Bbbt=[
    0 0 0 V1(:,1).'*dNx(1)   ...
    0 0 0 V1(:,2).'*dNx(2)   ...
    0 0 0 V1(:,3).'*dNx(3)   ...
    0 0 0 V1(:,4).'*dNx(4)
    0 0 0 V2(:,1).'*dNy(1)   ...
    0 0 0 V2(:,2).'*dNy(2)   ...
    0 0 0 V2(:,3).'*dNy(3)   ...
    0 0 0 V2(:,4).'*dNy(4)
    0 0 0 V1(:,1).'*dNy(1)+V2(:,1).'*dNx(1)   ...
    0 0 0 V1(:,2).'*dNy(2)+V2(:,2).'*dNx(2)   ...
    0 0 0 V1(:,3).'*dNy(3)+V2(:,3).'*dNx(3)   ...
    0 0 0 V1(:,4).'*dNy(4)+V2(:,4).'*dNx(4)];
  
  Bbbt_full(:,:,loop)=Bbbt;
  
end
end