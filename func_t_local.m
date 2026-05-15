function [v_x, v_y] = func_t_local(xp, v_z, method, option)
% FUNC_LOCAL_AXES_COMPREHENSIVE Defines corner-specific local axes
% Outputs: v_x, v_y, v_z are all [4x3] matrices (one vector per corner)
% method:
% 1 = element side, option: 1 = side 1-2, 2 = side 1-4
% 2 = axis plane, option: 1 = XZ, 2 = YZ, 3 = XY
% 3 = global axis paralel, option: 1= X axis, 2 = Y axis, 3 = Z axis

    if nargin < 3
        option = 1; 
    end

    % % Pre-allocate outputs
    % v_x = zeros(4,3);
    % v_y = zeros(4,3);

    switch method
        case 1
            % =============================================================
            % METHOD 1: From an element side
            % =============================================================
            if option == 1
                v_x_raw = xp(2,:) - xp(1,:); % Side 1-2
            elseif option == 2
                v_x_raw = xp(4,:) - xp(1,:); % Side 1-4
            else
                error('Method 1 requires option 1 or 2.');
            end
            
            % Normalize the 1x3 vector, then copy it 4 times to make it 4x3
            v_x_unit = v_x_raw / norm(v_x_raw);
            v_x = repmat(v_x_unit, 4, 1);
            
            % Vectorized cross product (crosses each row independently)
            v_y = cross(v_z, v_x, 2); 
            
        case 2
            % =============================================================
            % METHOD 2: Intersection with a coordinate plane
            % =============================================================
            if option == 1
                plane_normal = [0, 1, 0]; % XZ plane
            elseif option == 2
                plane_normal = [1, 0, 0]; % YZ plane
            elseif option == 3
                plane_normal = [0, 0, 1]; % XY plane
            else
                error('Method 2 requires option 1, 2, or 3.');
            end
            
            % Copy the plane normal 4 times
            p_norm_4x3 = repmat(plane_normal, 4, 1);
            
            % Intersection of planes is the cross product of their normals
            v_x_raw = cross(p_norm_4x3, v_z, 2);
            
            % Check if any of the 4 nodes are singular
            mags = vecnorm(v_x_raw, 2, 2);
            is_singular = mags < 1e-6;
            
            if any(is_singular)
                % Fallback for singular nodes (use Side 1-2)
                fallback_x = xp(2,:) - xp(1,:);
                fallback_x = fallback_x / norm(fallback_x);
                v_x_raw(is_singular, :) = repmat(fallback_x, sum(is_singular), 1);
            end
            
            % Normalize row-by-row
            v_x = v_x_raw ./ vecnorm(v_x_raw, 2, 2);
            v_y = cross(v_z, v_x, 2);

        case 3
            % =============================================================
            % METHOD 3: Parallel to a global axis
            % =============================================================
            if option == 1
                v_x_raw = [1, 0, 0];
            elseif option == 2
                v_x_raw = [0, 1, 0];
            elseif option == 3
                v_x_raw = [0, 0, 1];
            else
                error('Method 3 requires option 1, 2, or 3.');
            end
            
            v_x = repmat(v_x_raw, 4, 1);
            v_y_raw = cross(v_z, v_x, 2);
            
            % Check for singularity
            mags = vecnorm(v_y_raw, 2, 2);
            is_singular = mags < 1e-6;
            
            if any(is_singular)
                error('Element normal is parallel to chosen axis at one or more nodes.');
            end
            
            v_y = v_y_raw ./ vecnorm(v_y_raw, 2, 2);
            
        otherwise
            error('Invalid method selected. Choose 1, 2, or 3.');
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