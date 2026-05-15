





clear
clc

A=500
B=1000
n=4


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
      x(i,j)=Lx1;
      y(i,j)=0;
    elseif j==n+1
      x(i,j)=Lx2;
      y(i,j)=B;
    elseif i==1
      x(i,j)=0;
      y(i,j)=Ly1;
    elseif i==n+1
      x(i,j)=A;
      y(i,j)=Ly2;
    else
      x(i,j) = (Ly1 - (B*Lx1)/(Lx1 - Lx2))/((Ly1 - Ly2)/A - B/(Lx1 - Lx2));
      y(i,j) =(B*(Lx1 - (Ly1 - (B*Lx1)/(Lx1 - Lx2))/((Ly1 - Ly2)/A - B/(Lx1 - Lx2))))/(Lx1 - Lx2);
    end
  end
end
z=zeros(size(x))
surf(x,y,z)

node=[x(:) y(:) z(:)];




