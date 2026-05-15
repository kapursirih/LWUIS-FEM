function [t1_full,t2_full]=shell_t(type_n,n_full)
%% compute tangential vector t1

% Vector k (axis z)
k = [0 0 1].';

% Forced t1 if n==k
switch type_n
  case {'0i','0',0}; t1_default_direction=[1 0 0].';
  case '0j'; t1_default_direction=[0 1 0].';
  case '0k'; t1_default_direction=[0 0 1].';
end

t1_full=zeros(3,4);
t2_full=zeros(3,4);
for loop=1:4
    n=n_full(:,loop);
    if  cross(n,k)==0
        t1 = t1_default_direction;
    else
        t1 = cross(n,k);
    end
    t1_full(:,loop)=t1/vecnorm(t1);
    
    t2=cross(n,t1);
    t2_full(:,loop)=t2/vecnorm(t2);
end
end