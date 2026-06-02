function Fe = apply_integrated_line_load(xi_A, eta_A, xi_B, eta_B, L_segment, q_vector)
    % xi_A, eta_A: Natural coordinates of where the line starts in the element [-1 to 1]
    % xi_B, eta_B: Natural coordinates of where the line ends in the element [-1 to 1]
    % L_segment:   Physical length of the line segment INSIDE the element
    % q_vector:    [Fx, Fy, Fz, Mx, My, Mz] distributed load magnitude
    
    % Initialize equivalent nodal force vector for a 4-node element (4 nodes x 6 DOFs = 24)
    % Assuming a DKMQ24 or Q4 element structure
    Fe = zeros(24, 1); 
    
    % 1D Gaussian Quadrature points and weights (2-point integration is usually enough for linear loads)
    gauss_pts = [-1/sqrt(3), 1/sqrt(3)];
    weights   = [1, 1];
    
    % Jacobian of the 1D line mapping (ds = J_line * dt)
    J_line = L_segment / 2; 

    % Loop over Gauss points to integrate
    for i = 1:length(gauss_pts)
        t = gauss_pts(i);
        w = weights(i);
        
        % Interpolate to find xi and eta at this specific Gauss point on the line
        xi_pt  = 0.5 * (1 - t) * xi_A + 0.5 * (1 + t) * xi_B;
        eta_pt = 0.5 * (1 - t) * eta_A + 0.5 * (1 + t) * eta_B;
        
        % Evaluate Shape Functions N at (xi_pt, eta_pt)
        % Note: You must replace 'eval_shape_functions' with your actual DKMQ24/Q4 function
        % N should be a matrix sized [6 x 24] (DOFs per node x Total DOFs)
        N = eval_shape_functions(xi_pt, eta_pt); 
        
        % Add contribution to the force vector (N^T * q * det(J) * weight)
        Fe = Fe + N' * q_vector' * J_line * w;
    end
end