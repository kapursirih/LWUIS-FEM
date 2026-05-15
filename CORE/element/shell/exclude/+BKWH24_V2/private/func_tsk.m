function [tsk,Lk]=func_tsk(xn)

% x_ji
i=[1 2 3 4]; j=[2 3 4 1]; % k=[5 6 7 8];
xji=xn(j,:)-xn(i,:);

% Lk; Length of the element's side
Lk=vecnorm(xji,2,2); % euclidean norm vector

%t_sk (eq.22)
tsk=(xji./Lk).';

end