clear
clc
% example of element's coordinate
x_i  =[0 3 0
  6 2 0
  9 6 0
  3 10 0]; 


  kap=5/6
  v=0.3
  h=1
  fb=[0;0;1;0;0;0]
E=10000
k_=5/6
h=1
v=0.3

% material
Dm=E*h/(1-v^2)
Db=E*h^3/(12*(1-v^2))  
Ds=k_*E*h/(2*(1+v))
Hm=Dm*[1 v 0
       v 1 0
       0 0 (1-v)/2]
Hb=Db*[1 v 0
       v 1 0
       0 0 (1-v)/2]
Hs=Ds*[1 0
    0 1]
  

  
  mat.E=E
  mat.v=v
  mat.kap=k_
  mat.h=h
  mat.Hm=Hm
  mat.Hb=Hb
  mat.Hs=Hs
  mat.Dm=Dm
  mat.Db=Db
  mat.Ds=Ds
  scaling.alpha=E*h^3/12*10^-3;
  scaling.alphabar=E*h/(2*(1+v))*10^-3;
  
  
  [K,F] = K_DKMQ24(x_i,mat,fb,scaling)