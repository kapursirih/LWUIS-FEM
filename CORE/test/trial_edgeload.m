clear
clc
node=[1 1 0
          2 1 0
          3 1 0
          4 1 0
          1 2 0
          2 2 0
          3 2 0
          4 2 0
          1 3 0
          2 3 0
          3 3 0
          4 3 0
          1 4 0
          2 4 0
          3 4 0
          4 4 0];      
nodeID=[1 5 9 13]
nodemap=[1 5 9 13
    2 6 10 14
    3 7 11 15
    4 8 12 16]
ndof=6;
fdof=[0.1 0.5 1 0 0 0]
[F]=func_dist_force(node,nodeID,ndof,fdof)
Fnode=reshape(F,ndof,[]).'
scatter3(node(:,1),node(:,2),node(:,3)) 
hold on
quiver3(node(:,1),node(:,2),node(:,3),Fnode(:,1)*0,Fnode(:,2)*0,Fnode(:,3))
quiver3(node(:,1),node(:,2),node(:,3),Fnode(:,1),Fnode(:,2)*0,Fnode(:,3)*0)
quiver3(node(:,1),node(:,2),node(:,3),Fnode(:,1)*0,Fnode(:,2),Fnode(:,3)*0)
hold off
function [F]=func_dist_force(node,nodeID,ndof,fdof)

node_list=node(nodeID,:)
ID=find(fdof)
% syms x; func=varmat(1)*x^2+varmat(2)*x+varmat(3);
intfunc=@(x) x; %fungsi integral dengan c=0

n=size(node_list,1); % jumlah nodal sisi kanan tinjauan
xseg=diff(node_list,1); % panjang segmen antar node
dseg=[0; cumsum((xseg(:,1).^2+xseg(:,2).^2+xseg(:,3).^2).^0.5)]

i=1;xa=dseg(1);xb=dseg(2)/2; %tinjau titik pertama
% load(i)=int(func,x,xa,xb);
load(i)=intfunc(xb)-intfunc(xa);


i=n; xa=dseg(end)-(dseg(end)-dseg(end-1))/2; xb=dseg(end);
% load(i)=int(func,x,xa,xb);
load(i)=intfunc(xb)-intfunc(xa);

for i=2:n-1 %tinjau titik lainnya
xa=dseg(i)-(dseg(i)-dseg(i-1))/2; 
xb=dseg(i)+(dseg(i+1)-dseg(i))/2;
% load(i)=int(func,x,xa,xb);
load(i)=intfunc(xb)-intfunc(xa);
end
    
f=zeros(ndof,size(node,1)); %f global
for i=1:length(ID)
f(ID(i),nodeID)=load.*fdof(ID(i));%apply f parabola into f global
end
F=f(:)
end