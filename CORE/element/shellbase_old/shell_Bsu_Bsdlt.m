
function [Bsu_full,Bsdlt_full]=shell_Bsu_Bsdlt(A_gm,A_u,A_dlt,C0_full)

fun_Ngm=@(s,t) 1/2*[1-t 0 1+t 0; 0 1+s 0 1-s];

r=1/sqrt(3);
gs=[-r -r; r -r; r r; -r r];

for loop=1:4
    s = gs(loop,1);
    t = gs(loop,2);
  Ngm=fun_Ngm(s,t);
    C0 = C0_full(:,:,loop);

    
  % Bs_gamma (eq.39)
  Bsgm=C0.'*Ngm*A_gm;
  
  Bsu=Bsgm*A_u;
  Bsu_full(:,:,loop)=Bsu;

  Bsdlt=Bsgm*A_dlt;    
  Bsdlt_full(:,:,loop)=Bsdlt;
    
end

