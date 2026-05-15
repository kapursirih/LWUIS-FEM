

function [fn]=func_dist_force(node,nodeID,ndof,fdof)

node_list=node(nodeID,:);
ID=find(fdof);
% syms x; func=varmat(1)*x^2+varmat(2)*x+varmat(3);
intfunc=@(x) x; %fungsi integral dengan c=0

n=size(node_list,1); % jumlah nodal sisi kanan tinjauan
xseg=diff(node_list,1); % panjang segmen antar node
dseg=[0; cumsum((xseg(:,1).^2+xseg(:,2).^2+xseg(:,3).^2).^0.5)];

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

fn=zeros(length(nodeID),length(fdof)+1);
for i=1:length(nodeID)
    fn(i,:)=[nodeID(i) fdof.*load(i)];
end

% f=zeros(ndof,size(node,1)); %f global
% for i=1:length(ID)
% f(ID(i),nodeID)=load.*fdof(ID(i));%apply f parabola into f global
% end
% F=f(:)

end