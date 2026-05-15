function [K_el] = func_K(xn,Hb,Hs,gs_b,w_b,gs_s,w_s)
sz=size(gs_b,1);
Kb=zeros(12,12);
for loop=1:sz
    s=gs_b(loop,1); t=gs_b(loop,2);
    dNst=dN(s,t);
    J=dNst*xn(:,1:2);
    dNxy=J\dNst; % consist of [dNx(1:4); dNy(1:4)]
    dNx=dNxy(1,:);
    dNy=dNxy(2,:);

    Bb=func_Bb(dNx,dNy);

    Kb = Kb+Bb'*Hb*Bb*det(J)*w_b(loop);
end


sz=size(gs_s,1);
Ks=zeros(12,12);
for loop=1:sz
    s=gs_s(loop,1); t=gs_s(loop,2);
    Nst=N(s,t);
    dNst=dN(s,t);
    J=dNst*xn(:,1:2);
    dNxy=J\dNst; % consist of [dNx(1:4); dNy(1:4)]
    dNx=dNxy(1,:);
    dNy=dNxy(2,:);

    Bs=func_Bs(dNx,dNy,Nst);

    Ks = Ks+Bs'*Hs*Bs*det(J)*w_s(loop);
end

K_el=Kb+Ks;

