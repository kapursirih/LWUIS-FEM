function [t_1,t_2]=func_vec_t_V2(n_i,a_1)
% temporary disabled for type-2


% script for calculating vector t_1 and t_2, there is 2 options for calculating t_1 by 'type' variable.
% type 1 using cross product vector n to k, type 2 using the same vector a_1
%
% n_i = vector normal of all corner node
% type = (1) calculate vector t_1 by cross product vector n to [0 0 1]
%        (2) calculate vector t_1 equal to vector a_1
% a_1, a_2 = vector garis singgung (differensial terhadap s dan t) of all corner node

gs=[-1 -1; 1 -1; 1 1; -1 1];
sz=zeros(3,size(gs,1)); t_1=sz; t_2=sz;
for loop=1:size(gs,1)
    a11=dot(a_1(:,loop),a_1(:,loop));
    t_1(:,loop)=a_1(:,loop)/sqrt(a11);
    t_2(:,loop)=cross(n_i(:,loop),t_1(:,loop));
end