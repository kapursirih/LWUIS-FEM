





clear
clc

syms x1 y1 x2 y2 x

A=10
B=10
n=16


dL1=[0 cumsum(1:1:n)]
dL1=dL1/dL1(end)

dL2=[cumsum([0 n:-1:1])]
dL2=dL2/dL2(end)




for j=1:n+1
for i=1:n+1
  Lx1=dL1(i)*A;
  Lx2=dL2(i)*A;
  Ly1=dL1(j)*B;
  Ly2=dL2(j)*B;  
if j==1
  xs(i,j)=Lx1;
  ys(i,j)=0;
elseif j==n+1
    xs(i,j)=Lx2;
  ys(i,j)=B;
elseif i==1
      xs(i,j)=0;
  ys(i,j)=Ly1;
elseif i==n+1
      xs(i,j)=A;
  ys(i,j)=Ly2;  
else
    fa(x)=func_linear_x(x,Lx1,0,Lx2,B);
      fb(x)=func_linear_x(x,0,Ly1,A,Ly2);
xs(i,j)=solve(fa==fb,x);
ys(i,j)=fa(xs(i,j));
end
end
end






function y=func_linear_x(x,x1,y1,x2,y2)
y(x)=(y2-y1)/(x2-x1)*(x-x1)+y1;
end

function x=func_linear_y(x,x1,y1,x2,y2)
x(y)=(x2-x1)/(y2-y1)*(x-x1)+x1;
end