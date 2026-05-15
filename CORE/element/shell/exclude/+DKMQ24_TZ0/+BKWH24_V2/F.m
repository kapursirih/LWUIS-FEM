function [F_EL]=F(xp,fb)

% shape function
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)

Val=1/sqrt(3);
xiGs=[-Val; Val; Val; -Val];
etGs=[-Val; -Val; Val; Val];
[~,dA_Gs]=func_n(xiGs,etGs,xp);

% preallocation
ndof=length(fb); 
sz=length(dA_Gs);
fn=zeros(ndof,sz);
for loop=1:4 % loop for force matrix
    dA=dA_Gs(loop); % area
    xi=xiGs(loop); % get xi
    et=etGs(loop); % get eta
    fn=fn+fb*N(xi,et)*dA; % force node equivalent (ndof x node count)   
end
F_EL=fn(:); % node force equivalent (column)

end