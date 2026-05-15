function [N,M,T]=Mm(Hm,Hb,Hs,xn,np_ovr,t1f,u_EL)
% notes
%
% get output 
% N : axial force
% M : moment force
% T : shear force
% by input
% Hm : material membrane rigidity
% Hb : material bending rigidity
% Hs : material trans. shear rigidity
% xn : quadrilateral nodes coordinate on the 3D space (X,Y,Z)
% np_ovr : normal vector override (for normal real or average)
% t1f : forced of tangential vector t1 if n==k
% scal_fic : fictive scaling for fictitious stiffness 


ndof=6; % number of DOF
numgs=4; % number of gauss point

% calculate normal vector on the nodes
xin=[-1; 1; 1; -1]; % xi coordinate of the nodes
etn=[-1; -1; 1; 1]; % eta coordinate of the nodes
[nn,~]=func_n(xin,etn,xn); % normal vector on the notes

% calculate tangential vector t1 t2 on the nodes
[t1n,t2n]=func_t(nn,t1f); % orthonormal tangential vector t1 and t2

% calculate RN tensor matrix on the nodes
[RNi]=func_RNi(nn);  % RN tensor = function RN (normal vector)

% calculate function for output
% tsk: tangential vector on the side of element
% Lk : length of the side of the element (Lk)
[tsk,Lk]=func_tsk(xn);  % t get tangential vector on the side of element (tsk) and length of the elemnt (Lk)

% calculate normal vector on the gauss point
Val=1/sqrt(3); % gauss point value
xigs=[-Val; Val; Val; -Val]; % xi of the gauss point
etgs=[-Val; -Val; Val; Val]; % eta of the gauss point
[ngs,dAgs]=func_n(xigs,etgs,xn); % get normal vector ngs and area dA

% calculate tangential vector on the gauss point
[t1gs,t2gs]=func_t(ngs,t1f); % get tangential vector on the gauss point (t1gs, t2gs)

% preallocation size
sz=length(dAgs);
k00=zeros(sz);
Kbdlt=k00;
Ksdlt=k00;
k000=zeros(ndof*sz,sz);
Ksudlt=k000;
Kbudlt=k000;
Kbudlts=k000;
for loop=1:numgs
    dA=dAgs(loop); % get area
    xi=xigs(loop); % get xi coordinate
    et=etgs(loop); % get eta coordinate
    t1=t1gs(:,loop); % get t1 vector
    t2=t2gs(:,loop); % get t2 vector
    C0=func_C0(xi,et,t1,t2,xn); % calc. C0 (like jacobian)
    Bsgm=func_Bsgm(xi,et,Lk,C0);  % calc. Bs-gamma
    Bbu=func_Bbu(xi,et,t1,t2,C0,nn,RNi); % calc. B-bu
    Bbus=func_Bbus(xi,et,t1,t2,C0,nn,RNi); % calc. B-bu-s
    Bsu=func_Bsu(nn,Lk,tsk,RNi,Bsgm); % % calc. B-su
    Bbdlt=func_Bbdlt(xi,et,t1,t2,C0,tsk); % calc. Bb-delta
    Bsdlt=func_Bsdlt(Bsgm); % calc. Bs-delta

    Kbdlt=Kbdlt+Bbdlt.'*Hb*Bbdlt*dA; % integration part of Kb-delta
    Ksdlt=Ksdlt+Bsdlt.'*Hs*Bsdlt*dA; % integration part of Ks-delta

    Kbudlt=Kbudlt+Bbu.'*Hb*Bbdlt*dA; % integration part of Kb-u-delta
    Kbudlts=Kbudlts+Bbus.'*Hb*Bbdlt*dA; % integration part of Kb-u-delta-s
    Ksudlt=Ksudlt+Bsu.'*Hs*Bsdlt*dA; % integration part of Ks-u-delta
end

Kdlt=Kbdlt+Ksdlt; % calculate Kb-delta
Kudlt=Ksudlt+Kbudlt; % calculate Ku-delta
% first variant: Kudlt=Ksudlt+Kbudlt
% second variant: Kudlt=Ksudlt+Kbudlts
Kdltu=Kudlt.'; % calculate Kdelta-u

% preallocate
N=zeros(4,3);
M=zeros(4,3);
T=zeros(4,2);
for loop=1:4 % loop for all nodes point
    xi=xin(loop); % get xi coordinate
    et=etn(loop); % get eta coordinate
    t1=t1n(:,loop); % get t1 vector
    t2=t2n(:,loop); % get t2 vector
    C0=func_C0(xi,et,t1,t2,xn); % calc. C0 (like jacobian)
    Bsgm=func_Bsgm(xi,et,Lk,C0); % calc. Bs-gamma
    Bm=func_Bm(xi,et,t1,t2,C0); % calc. Bm
    Bbu=func_Bbu(xi,et,t1,t2,C0,nn,RNi); % calc. B-bu
    Bsu=func_Bsu(nn,Lk,tsk,RNi,Bsgm); % % calc. B-su
    Bbdlt=func_Bbdlt(xi,et,t1,t2,C0,tsk); % calc. Bb-delta
    Bsdlt=func_Bsdlt(Bsgm); % calc. Bs-delta

    Bb=Bbu-Bbdlt/Kdlt*Kdltu; % calculate Bb
    Bs=Bsu-Bsdlt/Kdlt*Kdltu; % calculate Bs

    N(loop,:)=(Hm*Bm*u_EL); % calculate axial force
    M(loop,:)=(Hb*Bb*u_EL); % calculate moment force
    T(loop,:)=(Hs*Bs*u_EL); % calculate shear force
end

end
