function  phi_k = func_orthotrop_phi_k_(Lk_list,t1_list,t2_list,tsk_list,Hb,Hs)

% ensure input

phi_k = zeros(4,1);
for idx = 1:4
    Lk = Lk_list(idx);
    t1 = t1_list(idx,:);
    t2 = t2_list(idx,:);
    tsk = tsk_list(idx,:);

Ck = dot(t1,tsk);
Sk = dot(t2,tsk);

Rk1 = [Sk^2 Ck^2 Sk*Ck
       Ck^2 Sk^2 -Sk*Ck
      -2*Sk*Ck 2*Sk*Ck Sk^2-Ck^2];

Rk2 = [Sk Ck
      -Ck Sk];


Hbk = Rk1.' * Hb *Rk1;
Hsk = Rk2.' * Hs * Rk2;

inv_Hsk = inv(Hsk);

phi_k(idx) = (inv_Hsk(2,1) * Hbk(3,2) + inv_Hsk(2,2) * Hbk(2,2) ) * (12/Lk^2);

end