function C0=func_C0(xi,et,t1,t2,xn)  

dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta


% a_1 & a_2 (eq. 4); size=3x1; covariant base
  a_1=(dN_s(et)*xn).';
  a_2=(dN_t(xi)*xn).';
  
  % a (eq. 7) size=2x2; metric tensor
  a=[dot(a_1,a_1) dot(a_1,a_2);
    dot(a_2,a_1) dot(a_2,a_2)];
  
  % (eq.10) size=3x2; gabungan dari contra covariant vector of a_1 (size=3x1) & a_2 (size=3x1)
  a__=[a_1 a_2]/a;

  % C_superscript_0(eq.14) size=2x2; relation of differential calc between isoparametric and local coodrinate
  C0=a__.'*[t1 t2];

end