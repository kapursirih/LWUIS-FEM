function [N,M,T]=Mm(Hm,Hb,Hs,xn,np_ovr,t1f,u_EL)

ndof=6;
numGsPt=4; % number of gauss point

xip=[-1; 1; 1; -1];
etp=[-1; -1; 1; 1];
[nn,~]=func_n(xip,etp,xn);

tf=[1 0 0];
[t1n,t2n]=func_t(nn,tf);

[RNi]=func_RNi(nn);

[tsk,Lk]=func_tsk(xn);

Val=1/sqrt(3);
xiGs=[-Val; Val; Val; -Val];
etGs=[-Val; -Val; Val; Val];
[~,dA_Gs]=func_n(xiGs,etGs,xn);

% preallocation size
sz=length(dA_Gs);
% preallocation
k0=zeros(ndof*sz);
Km=k0;
Ksu=k0;
Kbu=k0;
% preallocation
k00=zeros(sz);
Kbdlt=k00;
Ksdlt=k00;
% preallocation
k000=zeros(ndof*sz,sz);
Ksudlt=k000;
Kbudlt=k000;
Kbudlts=k000;

for loop=1:numGsPt
    dA=dA_Gs(loop);
    xi=xiGs(loop);
    et=etGs(loop);
    t1=t1n(:,loop);
    t2=t2n(:,loop);
    C0=func_C0(xi,et,t1,t2,xn);
    Bsgm=func_Bsgm(xi,et,Lk,C0);
    Bm=func_Bm(xi,et,t1,t2,C0);
    Bbu=func_Bbu(xi,et,t1,t2,C0,nn,RNi);
    Bbus=func_Bbus(xi,et,t1,t2,C0,nn,RNi);
    Bsu=func_Bsu(nn,Lk,tsk,RNi,Bsgm);
    Bbdlt=func_Bbdlt(xi,et,t1,t2,C0,tsk);
    Bsdlt=func_Bsdlt(Bsgm);

    Kbdlt=Kbdlt+Bbdlt.'*Hb*Bbdlt*dA;
    Ksdlt=Ksdlt+Bsdlt.'*Hs*Bsdlt*dA;

    Kbudlt=Kbudlt+Bbu.'*Hb*Bbdlt*dA;
    Kbudlts=Kbudlts+Bbus.'*Hb*Bbdlt*dA;
    Ksudlt=Ksudlt+Bsu.'*Hs*Bsdlt*dA;
end


Kdlt=Kbdlt+Ksdlt;
Kudlt=Ksudlt+Kbudlt;
% another variant: Kudlt=Ksudlt+Kbudlts
% Kudlt=Ksudlt+Kbudlts;
Kdltu=Kudlt.';


for loop=1:4
    xi=xiGs(loop);
    et=etGs(loop);
    t1=t1n(:,loop);
    t2=t2n(:,loop);
    C0=func_C0(xi,et,t1,t2,xn);
    Bsgm=func_Bsgm(xi,et,Lk,C0);
    Bm=func_Bm(xi,et,t1,t2,C0);
    Bbu=func_Bbu(xi,et,t1,t2,C0,nn,RNi);
    Bbus=func_Bbus(xi,et,t1,t2,C0,nn,RNi);
    Bsu=func_Bsu(nn,Lk,tsk,RNi,Bsgm);
    Bbdlt=func_Bbdlt(xi,et,t1,t2,C0,tsk);
    Bsdlt=func_Bsdlt(Bsgm);

    Bb=Bbu-Bbdlt/Kdlt*Kdltu;
    Bs=Bsu-Bsdlt/Kdlt*Kdltu;

    N(loop,:)=(Hm*Bm*u_EL);
    M(loop,:)=(Hb*Bb*u_EL);
    T(loop,:)=(Hs*Bs*u_EL);
end

end
