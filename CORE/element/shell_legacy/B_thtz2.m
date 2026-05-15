function [B,dA_recap] = B_thtz(x_n,mat,type_n,gs)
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
dN_s=@(t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta
% dP_s=@(s,t) 1/2*[2*s*(t-1) (1-t^2) -2*s*(t+1) -(1-t^2)]; % first derrivative of quadratic shape function with respect to xi
% dP_t=@(s,t) 1/2*[(s^2-1) -2*t*(s+1) (1-s^2) 2*t*(s-1)]; % first derrivative of quadratic shape function with respoect to eta
% Ngm=@(s,t) 1/2*[1-t 0 1+t 0; 0 1+s 0 1-s];

%preallocation
gs_edge=[-1 -1; 1 -1; 1 1; -1 1];
sz=zeros(3,size(gs_edge,1)); n_i=sz;
% t_1=sz; t_2=sz;
dA_recap=zeros(1,4);
%looping for vector normal n on edge point
for loop=1:size(gs_edge,1)
  
  % xi & eta; get xi & eta coordinate-i from gauss point list
  s=gs_edge(loop,1); t=gs_edge(loop,2);
  
  % a_1 & a_2 (eq. 4); size=3x1; covariant base
  a_1=(dN_s(t)*x_n).';
  a_2=(dN_t(s)*x_n).';
  
  % a (eq. 7) size=2x2; metric tensor
  a=[dot(a_1,a_1) dot(a_1,a_2);
    dot(a_2,a_1) dot(a_2,a_2)];
  
  % dA(eq.9) root of determinant of metric tensor a, if it calculate on gauss point, it is equal to the part of area element
  dA=sqrt(det(a));
  
  % vector n_edge (eq.5) size=3x1; normal vector unit on edge (node)
  n_i(:,loop)=cross(a_1,a_2)/dA;
  dA_recap(loop)=dA;
end

%preallocation
ndof=6;
B_thtz_recap=zeros(1,ndof*4,4);
for loop=1:size(gs,1)
  s=gs(loop,1); t=gs(loop,2);
  % C_superscript_0(eq.14) size=2x2; relation of differential calc between isoparametric and local coodrinate

  N_st=N(s,t);
  nx_i=n_i(1,:);
  ny_i=n_i(2,:);
  nz_i=n_i(3,:);
  
  B_thtz=[
   0 0 0 N_st(1)*nx_i(1) N_st(1)*ny_i(1) N_st(1)*nz_i(1)...
   0 0 0 N_st(2)*nx_i(2) N_st(2)*ny_i(2) N_st(2)*nz_i(2)...
   0 0 0 N_st(3)*nx_i(3) N_st(3)*ny_i(1) N_st(3)*nz_i(3)...
   0 0 0 N_st(4)*nx_i(4) N_st(4)*ny_i(4) N_st(4)*nz_i(4)];

  %recap
  B_thtz_recap(:,:,loop)=B_thtz;
end

B.B_thtz_recap=B_thtz_recap;
end



