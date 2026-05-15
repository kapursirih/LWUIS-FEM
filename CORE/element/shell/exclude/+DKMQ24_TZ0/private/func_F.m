function [F]=func_F(dA_recap,fb)

% shape function
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)

% gauss points
r=1/sqrt(3); gs=[-r -r; r -r; r r; -r r];

% preallocation
ndof=length(fb); sz=length(dA_recap);
fn=zeros(ndof,sz);

for loop=1:4 % loop for force matrix
    % area
    dA=dA_recap(loop);
    % get xi and eta
    s=gs(loop,1); t=gs(loop,2);
    % force node equivalent (ndof x node count)   
    fn=fn+fb*N(s,t)*dA;
end

% node force equivalent (column)
F=fn(:);

end