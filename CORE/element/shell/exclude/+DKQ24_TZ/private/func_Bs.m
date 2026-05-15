function [Bs]=func_Bs(xi,et,Lk,C0,Au)

Ngm=@(s,t) 1/2*[1-t 0 1+t 0; 0 1+s 0 1-s];

% A_gamma(eq.38) size=4x4
Agm=1/2*diag([Lk(1) Lk(2) -Lk(3) -Lk(4)]);

Bsgm=C0.'*Ngm(xi,et)*Agm;

Bs=BsGm*Au;

end
