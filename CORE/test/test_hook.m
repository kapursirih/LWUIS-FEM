ELnode=4; % number of node in 1 element
sp=1; % element split, square=1 triangle=2


clear
clc

n=20
R2=100
n2=10
R1=50
theta2=150/180*pi();

theta1=theta2-pi()/2;
angle2=linspace(pi(),pi()-theta2,n+1);
angle1=linspace(-theta1-pi()/2,-pi()/2,n2+1); angle1(1)=[];

x0=[R2 R2+R2*cos(pi()-theta2)-R1*cos(-theta1-pi()/2)];
y0=[0   0+R2*sin(pi()-theta2)-R1*sin(-theta1-pi()/2)];

x=[R2*cos(angle2)+x0(1) R1*cos(angle1)+x0(2)];
y=[R2*sin(angle2)+y0(1) R1*sin(angle1)+y0(2)];

plot(x,y)
axis equal