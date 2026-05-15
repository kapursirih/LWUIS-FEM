function [M,Q]=func_M(xn,Hb,Hs,u_EL)
[gs,~] = gauss('second');
sz=size(gs,1);

M_gs=zeros(sz,3);
Q_gs=zeros(sz,2);
for loop=1:sz
    s=gs(loop,1); t=gs(loop,2);
    Nst=func_N(s,t);
    dNst=func_dN(s,t);
    J=dNst*xn(:,1:2);
    dNxy=J\dNst; % consist of [dNx(1:4); dNy(1:4)]
    dNx=dNxy(1,:);
    dNy=dNxy(2,:);

    Bb=func_Bb(dNx,dNy);
    Bs=func_Bs(dNx,dNy,Nst);

    M_gs(loop,:)=(Hb*Bb*u_EL); % calculate moment force
    Q_gs(loop,:)=(Hs*Bs*u_EL); % calculate shear force
end

gs_ex=1./gs;
M=zeros(sz,3);
Q=zeros(sz,2);
for loop=1:sz
    s=gs_ex(loop,1); t=gs_ex(loop,2);
    Nst=func_N(s,t);
    M(loop,:)=Nst*M_gs;
    Q(loop,:)=Nst*Q_gs;
end
