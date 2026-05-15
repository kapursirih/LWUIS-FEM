function [W]=W_4node(x,y,rho,h)
% mass matrix for 4 nodes with 3 dof per element
% x : matrix coordinate x axis
% y : matrix coodinate y axis
% rho : mass
% h : thickness
% W : lumped mass matrix

ndof=3; % 3 dof per element
nnode=4; % total nodes per element = 4

rm=rho*h; % membrane mass density
rmb=0; % couple membrane mass density
rb=rho*1/12*h^3; % bending mass density

% shape function and its derrivation function
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; %shape funct. l-order
dN=@(s,t) 1/4*[(-1+t) (1-t) (1+t) (-1-t);
    (-1+s) (-1-s) (1+s) (1-s)]; %diff. of shape funct. N

% integrating shape function  
r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r]; % gauss 2x2 coordinate
w=[1,1,1,1]; % corresponding weight gauss
N_int=zeros(3,1); % zero matrix for integrating shape function 
for n=1:4 % looping for 4 gauss point
  s=gs(n,1); t=gs(n,2); % get xi and eta coordinate
  Nst=N(s,t); % get result of shape function from assigned xi eta coordinate
  dNst =dN(s,t); % get result of differential shape function
  J=dNst*[x y]; det_J=det(J); % jacobian matrix and its determinant
  N_int=N_int+Nst*det_J*w(n); % accumulate of matrix of integrating shape function
end

rmat=[rm 0 0
      0 rb 0
      0 0 rb]; % mass matrix component
W=zeros(nnode*size(rmat)); % zero matrix lumped mass
for n=1:nnode % looping for 4 node
  index=ndof*(n-1)+(1:ndof); % get index (diagonal component)
  W(index,index)=rmat*N_int(n); % assigned mass matrix to its index of lumped mass
end
