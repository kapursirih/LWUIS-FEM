function [t1_elem, t2_elem] = func_t_local(xp, n_elem, method, option)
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
                t1_raw = xp(2,:) - xp(1,:); % Side 1-2
            elseif option == 2
                t1_raw = xp(4,:) - xp(1,:); % Side 1-4
            else
                error('Method 1 requires option 1 or 2.');
            end
            
            % Normalize the 1x3 vector, then copy it 4 times to make it 4x3
            t1_unit = t1_raw / norm(t1_raw);
            t1_elem = repmat(t1_unit, 4, 1);
            
            % Vectorized cross product (crosses each row independently)
            t2_elem = cross(n_elem, t1_elem, 2); 
            
        case 2
            % =============================================================
            % METHOD 2: Intersection with a coordinate plane
            % =============================================================
            if option == 1
                plane = [0, 1, 0]; % XZ plane
            elseif option == 2
                plane = [1, 0, 0]; % YZ plane
            elseif option == 3
                plane = [0, 0, 1]; % XY plane
            else
                error('Method 2 requires option 1, 2, or 3.');
            end
            
            % Copy the plane normal 4 times
            plane_elem = repmat(plane, 4, 1);
            
            % Intersection of planes is the cross product of their normals
            t1_raw = cross(plane_elem, n_elem, 2);
            
            % Check if any of the 4 nodes are singular
            mags = vecnorm(t1_raw, 2, 2);
            is_singular = mags < 1e-6;
            
            if any(is_singular)
                % Fallback for singular nodes (use Side 1-2)
                fallback_x = xp(2,:) - xp(1,:);
                fallback_x = fallback_x / norm(fallback_x);
                t1_raw(is_singular, :) = repmat(fallback_x, sum(is_singular), 1);
            end
            
            % Normalize row-by-row
            t1_elem = t1_raw ./ vecnorm(t1_raw, 2, 2);
            t2_elem = cross(n_elem, t1_elem, 2);

        case 3
            % =============================================================
            % METHOD 3: Parallel to a global axis
            % =============================================================
            if option == 1
                t1_raw = [1, 0, 0];
            elseif option == 2
                t1_raw = [0, 1, 0];
            elseif option == 3
                t1_raw = [0, 0, 1];
            else
                error('Method 3 requires option 1, 2, or 3.');
            end
            
            t1_elem = repmat(t1_raw, 4, 1);
            t2_raw = cross(n_elem, t1_elem, 2);
            
            % Check for singularity
            mags = vecnorm(t2_raw, 2, 2);
            is_singular = mags < 1e-6;
            
            if any(is_singular)
                error('Element normal is parallel to chosen axis at one or more nodes.');
            end
            
            t2_elem = t2_raw ./ vecnorm(t2_raw, 2, 2);
            
        otherwise
            error('Invalid method selected. Choose 1, 2, or 3.');
    end
end
