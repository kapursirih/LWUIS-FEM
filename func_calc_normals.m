function geom = func_calc_normals(geom, angle_tol)
% FUNC_CALC_NORMALS Generates Warped, Smooth, and Adaptive normal vectors
%
% Inputs:
%   geom      : Structure containing geom.xyz and geom.conn
%   angle_tol : Crease angle threshold in degrees (Optional, default = 25)
%
% Outputs:
%   geom.normal_ele     : [N_elems x 4 x 3] True geometric warped corner normals
%   geom.normal_avg      : [N_nodes x 4 x 3]     Smooth nodal average normal
%   geom.normal_adapt : [N_elems x 4 x 3] Crease-aware adaptive normal
% -------------------------------------------------------------------------

if nargin < 2
    angle_tol = 25;
end

xyz = geom.xyz;
conn = geom.conn;
num_elems = size(conn, 1);
num_nodes = size(xyz, 1);
num_conn = size(conn,2);

%% element normal calculation [N_elems x 4 x 3]

% get shape function
s_c = [-1; 1; 1; -1];
t_c = [-1; -1; 1; 1];
[~, dN_ds, dN_dt] = func_shape(s_c, t_c);

for ii = 1: num_elems
    xp = xyz(conn(ii,:), :);
    [~, ~, n_vec, ~] = func_basloc(dN_ds, dN_dt, xp);
    geom.normal_ele(ii, :, :) = n_vec;
end

%% averaged normal  calculation [N_elems x 3]
geom.normal_avg = zeros(num_elems, 4, 3); % Preallocate for speed
for ii = 1:num_elems
    for jj = 1:num_conn
        idx = conn(ii, jj);
        n_idx = reshape(geom.normal_ele(ii, jj, :), 1, 3);
        [row, col] = find( conn == idx);

        % import normal from data of element normal vector
        n_avg_sum = zeros(1, 3);
        for kk = 1:length(row)
            n_import = reshape(geom.normal_ele(row(kk), col(kk), :), 1, 3);
                n_avg_sum = n_avg_sum + n_import;
            
        end
        geom.normal_avg(ii,jj,:) = n_avg_sum ./ norm(n_avg_sum);
    end
end


%% adaptive normal calculation [N_elems x 4 x 3]
cos_tol = cosd(angle_tol);
geom.normal_adapt = zeros(num_elems, 4, 3); % Preallocate for speed
for ii = 1:num_elems
    for jj = 1:num_conn
        idx = conn(ii, jj);
        n_idx = reshape(geom.normal_ele(ii, jj, :), 1, 3);
        [row, col] = find( conn == idx);

        % import normal from data of element normal vector
        n_adapt_sum = zeros(1, 3);
        for kk = 1:length(row)
            n_import = reshape(geom.normal_ele(row(kk), col(kk), :), 1, 3);
            if dot(n_idx, n_import) > cos_tol % surface is not folded
                n_adapt_sum = n_adapt_sum + n_import;
            end
        end
        geom.normal_adapt(ii,jj,:) = n_adapt_sum ./ norm(n_adapt_sum);
    end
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




