
function Adlt=func_Adlt(Lk,v,kap,)



%phi_k (eq.45)
phi_k=2/(kap*(1-v))*h^2./Lk.^2;

phi_k=phi_k*0; %DKQ

% A_delta(eq.60) size=4x4
A_dlt=-2/3*diag(1+phi_k);
