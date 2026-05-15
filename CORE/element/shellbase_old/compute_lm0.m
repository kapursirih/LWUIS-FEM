function lm=compute_lm0(K)

%free vibration
M=eye(size(K));
mode=24;

[eigvek,lm]=eigs(K,M,mode,'sm'); %eigen (V as Vector, D as Value)
lm=diag(lm).';