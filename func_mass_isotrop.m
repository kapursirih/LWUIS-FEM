function [mass] = func_mass_isotrop(mat, sec)
% FUNC_MASS_ISOTROP Calculates mass properties for a homogeneous shell
% Inputs:
%   mat : Material struct containing density (mat.rho)
%   sec : Section struct containing thickness (sec.h)
% Outputs:
%   rho_m  : Translational mass (kg/m^2)
%   rho_b  : Rotational inertia (kg-m^2/m^2)
%   rho_mb : Coupling mass (always 0 for symmetric homogeneous shells)

    rho = mat.rho;
    h   = sec.h;
    
    % Analytical integration from -h/2 to h/2
    rho_m  = rho * h;
    rho_b  = rho * (h^3) / 12;
    rho_mb = 0;

    mass.rho_m = rho_m;
    mass.rho_b = rho_b;
    mass.rho_mb = rho_mb;

end