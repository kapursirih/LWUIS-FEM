x_n=[0 -0 -1
    1 0 1
    1 1 -1
    0 1 1]
E=10;
h=0.01;
v=0.1;
kap=1;
[mat]=func_mat_isotrop(E,h,v,kap)
fb=[0;0;-1;0;0]
scaling.alpha=E*h^3/12*10^-6;
scaling.alphabar=E*h/(2*(1+v))*10^-6;
[K,F] = K_DKMQ20_V2(x_n,mat,fb,scaling)
EL=[1 2 3 4]
trisurf(EL,x_n(:,1),x_n(:,2),x_n(:,3))
