function [rho_m, rho_b, rho_mb] = func_mass_composite(rho_layers, z_interfaces)
% FUNC_MASS_COMPOSITE Calculates mass properties for layered shells
% Inputs:
%   rho_layers   : [N x 1] vector of mass densities for each layer
%   z_interfaces : [(N+1) x 1] vector of z-coordinates for layer boundaries
%                  (e.g., [-h/2, ... , h/2])
% Outputs:
%   rho_m  : Translational mass (integral of rho dz)
%   rho_b  : Rotational inertia (integral of rho*z^2 dz)
%   rho_mb : Coupling mass (integral of rho*z dz)

    num_layers = length(rho_layers);
    
    rho_m  = 0;
    rho_b  = 0;
    rho_mb = 0;
    
    for k = 1:num_layers
        rho_k = rho_layers(k);
        z_top = z_interfaces(k+1);
        z_bot = z_interfaces(k);
        
        % Exact analytical integrals for layer k
        rho_m  = rho_m  + rho_k * (z_top - z_bot);
        rho_mb = rho_mb + rho_k * 0.5 * (z_top^2 - z_bot^2);
        rho_b  = rho_b  + rho_k * (1/3) * (z_top^3 - z_bot^3);
    end
end