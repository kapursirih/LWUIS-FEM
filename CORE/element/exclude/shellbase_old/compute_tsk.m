function [t_sk,Lk]=compute_t_sk(x_n)

% x_ji
i=[1 2 3 4]; j=[2 3 4 1]; % k=[5 6 7 8];
x_ji=x_n(j,:)-x_n(i,:);

% Lk; Length of the element's side
Lk=vecnorm(x_ji,2,2);

%t_sk (eq.22)
t_sk=(x_ji./Lk).';

end