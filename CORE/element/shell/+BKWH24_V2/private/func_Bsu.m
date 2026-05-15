

function [Bsu]=func_Bsu(nn,Lk,tsk,RNi,BsGm)

% normal vector on mid of k side (slide MITC pg 20)
i=[1 2 3 4]; j=[2 3 4 1]; % k=[5 6 7 8];
nk=1/2*(nn(:,i)+nn(:,j));
nxk=nk(1,:); nyk=nk(2,:); nzk=nk(3,:);


% A_u(eq.58 & 59)
Au=[
  -nxk(1)/Lk(1) -nyk(1)/Lk(1) -nzk(1)/Lk(1)  1/2*tsk(:,1).'*RNi(:,1,1) 1/2*tsk(:,1).'*RNi(:,2,1) 1/2*tsk(:,1).'*RNi(:,3,1)...
  nxk(1)/Lk(1)  nyk(1)/Lk(1)  nzk(1)/Lk(1)  1/2*tsk(:,1).'*RNi(:,1,2) 1/2*tsk(:,1).'*RNi(:,2,2) 1/2*tsk(:,1).'*RNi(:,3,2)...
  zeros(1,12)
  
  zeros(1,6)...
  -nxk(2)/Lk(2) -nyk(2)/Lk(2) -nzk(2)/Lk(2)  1/2*tsk(:,2).'*RNi(:,1,2) 1/2*tsk(:,2).'*RNi(:,2,2) 1/2*tsk(:,2).'*RNi(:,3,2)...
  nxk(2)/Lk(2)  nyk(2)/Lk(2)  nzk(2)/Lk(2)  1/2*tsk(:,2).'*RNi(:,1,3) 1/2*tsk(:,2).'*RNi(:,2,3) 1/2*tsk(:,2).'*RNi(:,3,3) ...
  zeros(1,6)
  
  zeros(1,12)...
  -nxk(3)/Lk(3) -nyk(3)/Lk(3) -nzk(3)/Lk(3)  1/2*tsk(:,3).'*RNi(:,1,3) 1/2*tsk(:,3).'*RNi(:,2,3) 1/2*tsk(:,3).'*RNi(:,3,3)...
  nxk(3)/Lk(3)  nyk(3)/Lk(3)  nzk(3)/Lk(3)  1/2*tsk(:,3).'*RNi(:,1,4) 1/2*tsk(:,3).'*RNi(:,2,4) 1/2*tsk(:,3).'*RNi(:,3,4)
  
  nxk(4)/Lk(4)  nyk(4)/Lk(4)  nzk(4)/Lk(4)  1/2*tsk(:,4).'*RNi(:,1,1) 1/2*tsk(:,4).'*RNi(:,2,1) 1/2*tsk(:,4).'*RNi(:,3,1)...
  zeros(1,12)...
  -nxk(4)/Lk(4) -nyk(4)/Lk(4) -nzk(4)/Lk(4)  1/2*tsk(:,4).'*RNi(:,1,4) 1/2*tsk(:,4).'*RNi(:,2,4) 1/2*tsk(:,4).'*RNi(:,3,4)];


  Bsu=BsGm*Au;
end