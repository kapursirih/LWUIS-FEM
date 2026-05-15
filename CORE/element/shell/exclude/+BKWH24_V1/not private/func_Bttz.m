function [Bttz] = func_Bttz(xi,et,nn)
% Update:
% matriks B calculation are in separate script file
%
% Reference
% [1] 1Irwan Katili, Jean-Lousi Batoz, Imam Jauhari Maknun, Aziz Hamdouni (2015) the development of DKMQ plate bending element for thick to thin shell analysis based on Naghdi/Reissner/Mindlin Shell theory
% [2] Wawan Chendrawan (1996) (Thesis) formulasi dan evaluasi dinamik getaran beban elemen cangkang discrete kirchhoff mindlin quadrilateral 24 DOF (DKMQ24)
% notasi _ : underscript __: upperscript

% get material and scaling variable
% v=mat.v; kap=mat.kap; h=mat.h;
% Hm=mat.Hm; Hb=mat.Hb; Hs=mat.Hs;
% E=mat.E; Dm=mat.Dm; Db=mat.Db; Ds=mat.Ds;
% alpha=scaling.alpha; alphabar=scaling.alphabar;

% (shape function) - OK
N=@(s,t) 1/4*[(1-s)*(1-t) (1+s)*(1-t) (1+s)*(1+t) (1-s)*(1+t)]; % linear shape function (table 1)
% P=@(s,t) 0.5*[(1-s^2)*(1-t) (1+s)*(1-t^2) (1-s^2)*(1+t) (1-s)*(1-t^2)];  %quadratic function (table 1)
% dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
% dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
% dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
% dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
% Ngm=@(s,t) 1/2*[1-t 0 1+t 0; 0 1+s 0 1-s];


%preallocation
  Nst=N(xi,et);
  nnx=nn(1,:);
  nny=nn(2,:);
  nnz=nn(3,:);
  Bttz=[
   0 0 0 Nst(1)*nnx(1) Nst(1)*nny(1) Nst(1)*nnz(1)...
   0 0 0 Nst(2)*nnx(2) Nst(2)*nny(2) Nst(2)*nnz(2)...
   0 0 0 Nst(3)*nnx(3) Nst(3)*nny(3) Nst(3)*nnz(3)...
   0 0 0 Nst(4)*nnx(4) Nst(4)*nny(4) Nst(4)*nnz(4)];
end


