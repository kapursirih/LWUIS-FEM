function [W]=W_3node(x,y,rho,h)
% mass matrix for 4 nodes with 3 dof per element
% x : matrix coordinate x axis
% y : matrix coodinate y axis
% rho : mass
% h : thickness
% W : lumped mass matrix

ndof=3; % 3 dof per element
nnode=3; % total nodes per element = 3

rm=rho*h; % membrane mass density
rmb=0; % couple membrane mass density
rb=rho*1/12*h^3; % bending mass density
rmat=[rm 0 0
      0 rb 0
      0 0 rb];

% shape function and its derrivation function
N=@(s,t) [1-s-t s t]; %shape funct.
dN=@(s,t) [-1 1 0
  -1 0 1]; %diff. of shape funct. N

gs=[0.5 0; 0.5 0.5; 0 0.5]; % gauss 3 coordinate
w=[1/6 1/6 1/6]; % corresponding weight gauss
N_int=zeros(3,1); % zero matrix for integrating shape function 
for n=1:3 % looping for 3 gauss point
  s=gs(n,1); t=gs(n,2); % get xi and eta coordinate
  Nst=N(s,t); % get result of shape function from assigned xi eta coordinate
  dNst =dN(s,t);% get result of differential shape function
  J=dNst*[x y]; det_J=det(J); % jacobian matrix and its determinant
  N_int=N_int+Nst*det_J*w(n); % accumulate of matrix of integrating shape function
end

rmat=[rm 0 0
      0 rb 0
      0 0 rb]; % mass matrix component
W=zeros(nnode*size(rmat)); % zero matrix lumped mass
for n=1:nnode % looping for 3 node
  index=ndof*(n-1)+(1:ndof); % get index (diagonal component)
  W(index,index)=rmat*N_int(n); % assigned mass matrix to its index of lumped mass
end
