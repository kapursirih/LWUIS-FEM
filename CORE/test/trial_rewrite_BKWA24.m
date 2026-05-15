
clear
clc
x_n=[10 0 0
     0 10 0
     0 5 5
     5 0 5]
  
s=1
t=1

%% calculate normal vector  on edge node
% calculate normal vector

for loop=1:4
s=gs(loop,1); t=gs(loop,2);

%calculate a_tilde_subscript
a_tld_sub_1=(dNi_s*x_n).';
a_tld_sub_2=(dNi_t*x_n).';

%calculate a
a=[dot(a_tld_sub_1,a_tld_sub_1) dot(a_tld_sub_1,a_tld_sub_2)
  dot(a_tld_sub_2,a_tld_sub_1) dot(a_tld_sub_2,a_tld_sub_2)];

%calculate a_tilde_superscript
a_tld_sup=[a_tld_sub_1 a_tld_sub_2]/a;

n_edge=cross(


% vector t_1 and t_2
switch type_n
  case '0'; [t1_edge_recap,t2_edge__recap]=func_vec_t_V0(n_edge_recap);
  case '0i'; [t1_edge_recap,t2_edge__recap]=func_vec_t_V0i(n_edge_recap);
  case '0j'; [t1_edge_recap,t2_edge__recap]=func_vec_t_V0j(n_edge_recap);
  case '0k'; [t1_edge_recap,t2_edge__recap]=func_vec_t_V0k(n_edge_recap);
  case '1'; [t1_edge_recap,t2_edge__recap]=func_vec_t_V1(n_edge_recap); 
end




%% calculate membrane stiffness

dN_s=@(s,t) 1/4*[(-1+t) (1-t) (1+t) (-1-t)]; % first derrivative of linear shape function with respect to xi
dN_t=@(s,t) 1/4*[(-1+s) (-1-s) (1+s) (1-s)]; % first derrivative of linear shape function with respect to eta

%calculate dNi_s and dNi_t based on xi eta (on each loop)
dNi_s=dN_s(s,t);
dNi_t=dN_t(s,t);

%calculate a_tilde_subscript
a_tld_sub_1=(dNi_s*x_n).';
a_tld_sub_2=(dNi_t*x_n).';

%calculate a
a=[dot(a_tld_sub_1,a_tld_sub_1) dot(a_tld_sub_1,a_tld_sub_2)
  dot(a_tld_sub_2,a_tld_sub_1) dot(a_tld_sub_2,a_tld_sub_2)];

%calculate a_tilde_superscript
a_tld_sup=[a_tld_sub_1 a_tld_sub_2]/a;
a_tld_sup_1=a_tld_sup(:,1)
a_tld_sup_2=a_tld_sup(:,1)

%calculate C0
C0=[dot(a_tld_sup_1,t1) dot(a_tld_sup_1,t2)
    dot(a_tld_sup-2,t1) dot(a_tld_sup_2,t2)];

%opt-1 calculate dN_x dN_y 
dN1_x=dNi_s(1)*C0(1,1)+dNi_t(1)*C0(2,1);
dN2_x=dNi_s(2)*C0(1,1)+dNi_t(2)*C0(2,1);
dN3_x=dNi_s(3)*C0(1,1)+dNi_t(3)*C0(2,1);
dN4_x=dNi_s(4)*C0(1,1)+dNi_t(4)*C0(2,1);
dN1_y=dNi_s(1)*C0(1,2)+dNi_t(1)*C0(2,2);
dN2_y=dNi_s(2)*C0(1,2)+dNi_t(2)*C0(2,2);
dN3_y=dNi_s(3)*C0(1,2)+dNi_t(3)*C0(2,2);
dN4_y=dNi_s(4)*C0(1,2)+dNi_t(4)*C0(2,2);

%opt-2 calculate dN_x dN_y
dNi=[dN_s(t); dN_t(s)].'*C0;
dN1_x=dNi(1,1);
dN2_x=dNi(2,1);
dN3_x=dNi(3,1);
dN4_x=dNi(4,1);
dN1_y=dNi(1,2);
dN2_y=dNi(2,2);
dN3_y=dNi(3,2);
dN4_y=dNi(4,2);

%calculate Bm
Bm=[
  dN1_x*t1.' 0 0 0 dN2_x*t1.' 0 0 0 dN3_x*t1.' 0 0 0 dN4_x*t1.' 0 0 0
  dN1_y*t2.' 0 0 0 dN2_y*t2.' 0 0 0 dN3_y*t2.' 0 0 0 dN4_y*t2.' 0 0 0
  dN1_y*t1.'+dN1_x*t2.' 0 0 0 dN2_y*t1.'+dN2_x*t2.' 0 0 0 dN3_y*t1.'+dN3_x*t2.' 0 0 0 dN4_y*t1.'+dN4_x*t2.' 0 0 0];
