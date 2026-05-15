clear
clc
N=4
alp=60/180*pi()
mesh1=3*N;
mesh2=3*N
tht1=linspace(0,-alp,mesh1+1)
% tht=90/180*pi()

R1=10
R2=20


x1=-R1*sin(tht1)
y1=R1*cos(tht1)

plot(x1,y1)


xb=(R1+R2)*sin(alp)
yb=(R1+R2)*cos(alp)


tht2=linspace(-alp,pi()/2,mesh2+1)

x2=xb+R2*sin(tht2)
y2=yb-R2*cos(tht2)



X=[x1 x2(2:end)]
Y=[y1 y2(2:end)]
tht=[tht1 tht2(2:end)]
  

hold on

plot(x2,y2)
quiver(X,Y,sin(tht),-cos(tht))

hold off