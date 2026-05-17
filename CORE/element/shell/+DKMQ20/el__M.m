function [Me] = el__M(xp, prop, misc)


rho_m = prop.rho_m;
rho_b = prop.rho_b;
rho_mb = prop.rho_mb;
num_dof = misc.num_dof;


% 2. Define the Base Inertia Tensor ONCE (used by both methods)
if num_dof == 5
    mu_tensor = [
        rho_m,  0,       0,     0,       rho_mb;
        0,      rho_m,   0,     -rho_mb, 0;
        0,      0,       rho_m, 0,       0;
        0,      -rho_mb, 0,     rho_b,   0;
        rho_mb, 0,       0,     0,       rho_b];
elseif num_dof == 6
    rho_fic = rho_b / 1000;
    mu_tensor = [
        rho_m,  0,       0,     0,       rho_mb, 0;
        0,      rho_m,   0,     -rho_mb, 0,      0;
        0,      0,       rho_m, 0,       0,      0;
        0,      -rho_mb, 0,     rho_b,   0,      0;
        rho_mb, 0,       0,     0,       rho_b   0;
        0,      0,       0,     0,       0,      rho_fic];
end

% 2x2 Gauss Quadrature Rule
r = 1 / sqrt(3);
xi_gs = [-r;  r;  r; -r];  % Gauss points xi
et_gs = [-r; -r;  r;  r];  % Gauss points eta
w_gs  = [ 1;  1;  1;  1];  % Explicit Gauss weights (w_i * w_j)

[N_gs, dN_ds_gs, dN_dt_gs]       = func_shape(xi_gs, et_gs);
[~, ~, ~, dA_gs] = func_basloc(dN_ds_gs, dN_dt_gs, xp);



% initialise mass matrix
Me = zeros(4 * num_dof, 4 * num_dof);

if strcmp(misc.mass_type, 'lumped')
    A_node = zeros(1, 4);
    if strcmp(misc.area_type, 'fast')
        % calculate area (fast method)
        diag1 = xp(3, :) - xp(1, :);
        diag2 = xp(4, :) - xp(2, :);
        Area  = 0.5 * norm(cross(diag1, diag2));
        A_node(1:4) = Area/4;

    elseif strcmp(misc.area_type, 'accurate')
        % calculate area (accurate method)
        for ii = 1:4
            N = N_gs(ii,:);
            dA = dA_gs(ii);
            weight = w_gs(ii);
            A_node = A_node + N * dA * weight;
        end
    end

    % mass matrix
    for ii = 1:4
        idx_start = (ii - 1) * num_dof + 1;
        idx_end   = ii * num_dof;
        Me(idx_start:idx_end, idx_start:idx_end) = A_node(ii) * mu_tensor;

    end

elseif strcmp(misc.mass_type, 'consistent')

    % Integrate the full kinetic energy field
    for ii = 1:4
        N = N_gs(ii,:);
        dA = dA_gs(ii);
        weight = w_gs(ii);


        % Build the 20x20 or 24x24 Shape Function Mapping Matrix
        N_mat = zeros(num_dof, 4 * num_dof);
        for jj = 1:4
            col_start = (jj - 1) * num_dof + 1;
            col_end   = jj * num_dof;
            N_mat(:, col_start:col_end) = eye(num_dof) * N(jj);
        end

        % Assemble the dense matrix
        Me = Me + (N_mat.' * mu_tensor * N_mat) * dA * weight;
    end
else
    % SAFETY NET 2: Wrong mass type
    error('Invalid misc.mass_type: "%s". Please choose "lumped" or "consistent".', misc.mass_type);
end
end


function [N, dN_ds, dN_dt] = func_shape(s, t)
% FUNC_SHAPE Calculates Bilinear Shape Functions
% Inputs: s, t (Natural coordinates)
% Outputs:
%   N     : [1x4] Shape function values
%   dN_ds : [1x4] Derivative w.r.t s
%   dN_dt : [1x4] Derivative w.r.t t
s = s(:);
t = t(:);
N = 0.25 .* [(1-s).*(1-t), (1+s).*(1-t), (1+s).*(1+t), (1-s).*(1+t)];
dN_ds = 0.25 .* [-(1-t),  (1-t), (1+t), -(1+t)];
dN_dt = 0.25 .* [-(1-s), -(1+s), (1+s),  (1-s)];
end

function [a1, a2, n_vec, dA] = func_basloc(dN_ds, dN_dt, xp)
% FUNC_BASLOC Computes Local Covariant Basis at Integration Points
% Inputs:
%   dN_ds, dN_dt : Shape function derivatives
%   xp           : Nodal coordinates
% Outputs:
%   a1, a2 : [4x3] Covariant base vectors (tangent to surface)
%   n_vec  : [4x3] Unit normal vectors
%   dA     : [4x1] Area Jacobian (Magnitude of cross product)
a1 = (dN_ds * xp);
a2 = (dN_dt * xp);
n_raw = cross(a1, a2, 2);
dA = vecnorm(n_raw, 2, 2);
n_vec = n_raw ./ dA;

% [SAFETY CHECK]
if any(dA < 1e-12)
    error('Element Jacobian is zero or negative. Check mesh for collapsed or inverted elements.');
end
end

