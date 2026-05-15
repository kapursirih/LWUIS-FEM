function [Nst]=func_N(s,t)

Nst=0.25*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)];

end