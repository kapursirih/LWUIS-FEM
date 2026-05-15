


function [t1n,t2n]=func_t(nn,t1f)
% temporary disabled for type-2
% script for calculating vector t_1 and t_2, there is 2 options for calculating t_1 by 'type' variable.
% type 1 using cross product vector n to k, type 2 using the same vector a_1
%
% n_i = vector normal of all corner node
% type = (1) calculate vector t_1 by cross product vector n to [0 0 1]
%        (2) calculate vector t_1 equal to vector a_1
% a_1, a_2 = vector garis singgung (differensial terhadap s dan t) of all corner node

i=[1;0;0];
j=[0;1;0];
k=[0;0;1];
% t1f=i; %forced on t1

sz=zeros(3,4);
t1n=sz;
t2n=sz;
for loop=1:4
    n=nn(:,loop);
    if  cross(n,k)==0
        t1=t1f;
    else
        t1=cross(n,k);
    end
    t2=cross(n,t1);
    t1n(:,loop)=t1/vecnorm(t1);
    t2n(:,loop)=t2/vecnorm(t2);
end