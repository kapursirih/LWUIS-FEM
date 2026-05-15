clear
clc
syms z x y
z=@(x,y) y.^2-x.^2;
% g=@(x,y,z) y.^2-x.^2-z
[diff(z,x); diff(z,y); -1]

n=@(x,y) [2*x -2*y 1+x*0+y*0]

[X,Y]=meshgrid(-0.5:0.1:0.5,-0.5:0.1:0.5)
Z=z(X,Y)
surf(X,Y,Z)

Z=z(X,Y)

N=n(X(:),Y(:))
N_=reshape(N,size(X,1),size(X,2),3)
Nu=N_(:,:,1)
Nv=N_(:,:,2)
Nw=N_(:,:,3)

hold on
quiver3(X,Y,Z,Nu,Nv,Nw)
axis equal
hold off
