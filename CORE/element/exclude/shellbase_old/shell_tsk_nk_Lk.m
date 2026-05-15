function [tsk,nk,Lk] = shell_tsk_nk_Lk(x_n,n_corner)

% x_ji
i=[1 2 3 4]; j=[2 3 4 1]; % k=[5 6 7 8];
x_ji=x_n(j,:)-x_n(i,:);

% Lk; Length of the element's side
Lk=vecnorm(x_ji,2,2);

% size=4(func)x4(point); apply  shape function with xi & eta coordinates
nk=1/2*(n_corner(:,i)+n_corner(:,j));

%t_sk (eq.22)
tsk=(x_ji./Lk).';