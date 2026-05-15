
function [K_EL]=K(Hm,Hb,Hs,xn,np_ovr,t1f,scal_fic)

ndof=6;
numGsPt=4; % number of gauss point
alpha=scal_fic(1);
% alphabar=scal_fic(2);

xin=[-1; 1; 1; -1];
etn=[-1; -1; 1; 1];
[nn,~]=func_n(xin,etn,xn);

tf=[1 0 0];
[t1n,t2n]=func_t(nn,tf);

[RNi]=func_RNi(nn);

[tsk,Lk]=func_tsk(xn);

Val=1/sqrt(3);
xigs=[-Val; Val; Val; -Val];
etgs=[-Val; -Val; Val; Val];
[ngs,dAgs]=func_n(xigs,etgs,xn);

tf=[1 0 0];
[t1gs,t2gs]=func_t(ngs,tf);

% preallocation size
sz=length(dAgs);
% preallocation
k0=zeros(ndof*sz);
Km=k0;
Ksu=k0;
Kbu=k0;
Kttz=k0;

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
    dA=dAgs(loop);
    xi=xigs(loop);
    et=etgs(loop);
    t1=t1gs(:,loop);
    t2=t2gs(:,loop);
    C0=func_C0(xi,et,t1,t2,xn);
    Bsgm=func_Bsgm(xi,et,Lk,C0);
    Bm=func_Bm(xi,et,t1,t2,C0);
    Bbu=func_Bbu(xi,et,t1,t2,C0,nn,RNi);
    Bbus=func_Bbus(xi,et,t1,t2,C0,nn,RNi);    
    Bsu=func_Bsu(nn,Lk,tsk,RNi,Bsgm);
    Bbdlt=func_Bbdlt(xi,et,t1,t2,C0,tsk);
    Bsdlt=func_Bsdlt(Bsgm);

    Bttz=func_Bttz(xi,et,nn);
    
    % Bttzbar=func_Bttzbar(xp);

    Km=Km+Bm.'*Hm*Bm*dA;
    Kbu=Kbu+Bbu.'*Hb*Bbu*dA;
    Ksu=Ksu+Bsu.'*Hs*Bsu*dA;

    Kbdlt=Kbdlt+Bbdlt.'*Hb*Bbdlt*dA;
    Ksdlt=Ksdlt+Bsdlt.'*Hs*Bsdlt*dA;

    Kbudlt=Kbudlt+Bbu.'*Hb*Bbdlt*dA;
    Kbudlts=Kbudlts+Bbus.'*Hb*Bbdlt*dA;
    Ksudlt=Ksudlt+Bsu.'*Hs*Bsdlt*dA;

    Kttz=Kttz+alpha*(Bttz.'*Bttz)*dA;
    % Kttzbar=Kttz+alphabar*(Bttzbar.'*Bttzbar)*dA);
end

Ku=Km+Kbu+Ksu;
Kdlt=Kbdlt+Ksdlt;

Kudlt=Ksudlt+Kbudlts; 
% first variant: Kudlt=Ksudlt+Kbudlt
% second variant: Kudlt=Ksudlt+Kbudlts

% Kudlt=Ksudlt+Kbudlts; 
Kdltu=Kudlt.';

K_EL=Ku-Kudlt/Kdlt*Kdltu+Kttz;
end