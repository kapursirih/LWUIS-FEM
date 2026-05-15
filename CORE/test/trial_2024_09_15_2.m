clear
clc

syms x1 y1 x2 y2 x y Lx1 Lx2 Ly1 Ly2 A B

  fa(y)=func_linear_y(y,Lx1,0,Lx2,B);
  fb(y)=func_linear_y(y,0,Ly1,A,Ly2);
ys=simplify(solve(fa==fb,y));
xs=simplify(fa(ys));

%% result1

xs = (Ly1 - (B*Lx1)/(Lx1 - Lx2))/((Ly1 - Ly2)/A - B/(Lx1 - Lx2));
ys =(B*(Lx1 - (Ly1 - (B*Lx1)/(Lx1 - Lx2))/((Ly1 - Ly2)/A - B/(Lx1 - Lx2))))/(Lx1 - Lx2);


xs=Lx1 + ((Lx1 - (A*Ly1)/(Ly1 - Ly2))*(Lx1 - Lx2))/(B*(A/(Ly1 - Ly2) - (Lx1 - Lx2)/B));
ys = -(Lx1 - (A*Ly1)/(Ly1 - Ly2))/(A/(Ly1 - Ly2) - (Lx1 - Lx2)/B);



function y=func_linear_x(x,x1,y1,x2,y2)
y(x)=(y2-y1)/(x2-x1)*(x-x1)+y1;
end

function x=func_linear_y(y,x1,y1,x2,y2)
x(y)=(x2-x1)/(y2-y1)*(y-y1)+x1;
end

