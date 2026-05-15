function [dNst]=func_dN(s,t)

dNst=1/4*[(-1+t) (1-t) (1+t) (-1-t);
  (-1+s) (-1-s) (1+s) (1-s)];
end