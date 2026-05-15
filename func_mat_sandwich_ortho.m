%{
clear
clc
in_mat.E_L_ref = 20;
in_mat.E_T_ref = 10;
in_mat.nu_LT_ref = 0.3;
in_mat.G_LT_ref = 3.3;
in_mat.G_LZ_ref = 1.1;
in_mat.G_TZ_ref = 2.2;
in_mat.tt_list = [0;0;0;0];
in_mat.h_list = [1;2;2;1];
in_mat.C_list = [4;2;2;4];
k11 = 5/6;
k22 = 5/6;
k12 = 0;
in_mat.kappa = [k11 k12; k12 k22];
in_mat.type = 'ortho';

out_mat = trial(in_mat);
Hm = out_mat.Hm
Hb = out_mat.Hb
Hmb = out_mat.Hmb
Hs = out_mat.Hs
%}
function mat = func_mat_sandwich_ortho(mat)

% extract variable
E_L_ref = mat.E_L_ref;
E_T_ref = mat.E_T_ref;
nu_LT_ref = mat.nu_LT_ref;
G_LT_ref = mat.G_LT_ref;

if ~isfield(mat, 'nu_TL_ref')
        % disp('nu_TL is not exists, will be calculated first.');
       mat.nu_TL_ref = mat.E_T_ref / mat.E_L_ref * mat.nu_LT_ref;
end
nu_TL_ref = mat.nu_TL_ref;



if ~isfield(mat, 'G_TZ_ref')
        % disp('G_TZ is not exists, will be calculated first.');
       mat.G_TZ_ref = mat.E_T_ref/(2*(1+mat.nu_TZ_ref));
end
G_TZ_ref = mat.G_TZ_ref;


if ~isfield(mat,'G_LZ_ref')
    % disp('G_LZ, will be equal to G_LT.');
           mat.G_LZ_ref = mat.G_LT_ref;
end
G_LZ_ref = mat.G_LZ_ref;



tt_list = mat.tt_list;
h_list = mat.h_list;
C_list = mat.C_list;
kappa = mat.kappa;
% type = in_mat.type;

h_total = sum(h_list); % total H
z_list = [0 cumsum(h_list)] - h_total/2; % get z of the edge of layer


% preallocation
Hm = zeros(3);
Hb = zeros(3);
Hmb = zeros(3);
Hs_bar = zeros(2);
for idx = 1:length(h_list) % run for all layer

    % get variable per layer
    tt = tt_list(idx);
    h =  h_list(idx);
    z_i = z_list(idx);
    z_ii = z_list(idx+1);
    z_i_bar = 0.5*(z_i + z_ii);
    % z_i_bar = abs(0.5*(z_i + z_ii));
    C = C_list(idx);

    % weaker variable depend on C factor
    E_L_i = E_L_ref / C; % get weaker E_L
    E_T_i = E_T_ref / C; % get weaker E_T
    nu_LT_i = nu_LT_ref;
    G_LT_i = G_LT_ref / C; % get weaker G_LT
    G_LZ_i = G_LZ_ref / C; % get weaker G_LZ
    G_TZ_i = G_TZ_ref / C; % get weaker G_TZ


    nu_TL_i = nu_TL_ref ; % eq.26

    Ctt = cosd(tt); % eq.27
    Stt = sind(tt); % eq.27

    R_L1 = [Ctt^2       Stt^2      Ctt*Stt
            Stt^2       Ctt^2      -Ctt*Stt
            -2*Ctt*Stt  2*Ctt*Stt  Ctt^2-Stt^2]; % eq.27, size 3x3

    R_L2 = [Ctt  Stt
            -Stt Ctt]; % eq. 27, size 2x2

    H_LL = E_L_i / (1-nu_LT_i * nu_TL_i); % eq.25
    H_TT = E_T_i / (1-nu_LT_i * nu_TL_i); % eq.25
    H_LT = E_L_i * nu_TL_i / (1 - nu_LT_i * nu_TL_i); % eq.25

    H_L = [H_LL H_LT 0
        H_LT H_TT 0
        0    0    G_LT_i]; % eq.24, size 3x3

    G_L = [G_LZ_i 0
        0    G_TZ_i]; % eq.24, size 2x2

    H = R_L1.' * H_L * R_L1; % eq.28, size 3x3
    G = R_L2.' * G_L * R_L2; % eq.28, size 3x3

    Hm = Hm + H*h; % eq.34
    Hb = Hb + 1/3 * H *(z_ii^3-z_i^3); % eq.35
    Hmb = Hmb + H * h *z_i_bar; %eq.36
    Hs_bar = Hs_bar + G * h; % eq.37

    mat.E_L(idx) = E_L_i; % get weaker E_L
    mat.E_T(idx) = E_T_i; % get weaker E_T
    mat.nu_LT(idx) = nu_LT_i;
    mat.nu_TL(idx) = nu_TL_i;
    mat.G_LT(idx) = G_LT_i; % get weaker G_LT
    mat.G_LZ(idx) = G_LZ_i; % get weaker G_LZ
    mat.G_TZ(idx) = G_TZ_i; % get weaker G_TZ

end
Hs = kappa .* Hs_bar; %eq.38


%store result
mat.Hm = Hm;
mat.Hb = Hb;
mat.Hmb = Hmb;
mat.Hs = Hs;
mat.H_LL = H_LL;
mat.h = h_total;

end
