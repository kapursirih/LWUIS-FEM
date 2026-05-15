function [F_EL]=F(xn,fb)
% notes
%
% get output 
% F_EL : node force equivalent (column format)
% by input
% xn : quadrilateral nodes coordinate on the 3D space (X,Y,Z)
% fb : body force corresponding to DOF

% shape function
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)

% calculate area dA of gauss point
Val=1/sqrt(3); % gauss point value
xigs=[-Val; Val; Val; -Val]; % xi of the gauss points
etgs=[-Val; -Val; Val; Val]; % eta of the gauss points
[~,dAgs]=func_n(xigs,etgs,xn); % get area dA

% preallocation
ndof=length(fb); 
sz=length(dAgs);
fn=zeros(ndof,sz);
for loop=1:4 % loop for force matrix
    dA=dAgs(loop); % area
    xi=xigs(loop); % get xi
    et=etgs(loop); % get eta
    fn=fn+fb*N(xi,et)*dA; % force node equivalent (ndof x node count)   
end
F_EL=fn(:); % node force equivalent (column)

end