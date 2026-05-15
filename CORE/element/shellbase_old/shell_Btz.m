
function [Btz_full] = shell_Btz(n_corners_full)
% shape function
fun_N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)


%preallocation
Btz_full=zeros(1,24,4);
% gs=[-1 -1; 1 -1; 1 1; -1 1];
r=1/sqrt(3);
gs=[-r -r; r -r; r r; -r r];
for loop=1:4

  s=gs(loop,1); 
  t=gs(loop,2);

  Nst=fun_N(s,t);
  
  nc1=n_corners_full(:,1).';
  nc2=n_corners_full(:,2).';
  nc3=n_corners_full(:,3).';
  nc4=n_corners_full(:,4).';
  
  Btz=[
   0 0 0 Nst(1)*nc1...
   0 0 0 Nst(2)*nc2...
   0 0 0 Nst(3)*nc3...
   0 0 0 Nst(4)*nc4];

  %recap
  Btz_full(:,:,loop)=Btz;
end