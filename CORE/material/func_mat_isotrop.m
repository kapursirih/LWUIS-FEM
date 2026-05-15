%==========================================================================
% FOR TESTING FUNCTION (Example Usage)
%==========================================================================
%{
mat_in.E     = 10.92e6;  % Young's Modulus
mat_in.h     = 0.1;      % Thickness
mat_in.nu    = 0.3;      % Poisson's Ratio (Note: use 'nu', not 'v')
mat_in.kappa = 5/6;      % Shear Correction Factor
[mat_out]    = func_mat_isotrop(mat_in);
%}

function [prop] = func_mat_isotrop(mat,sec)
% FUNC_MAT_ISOTROP Calculates constitutive matrices for an Isotropic Shell.
%
% This function computes the membrane (Hm), bending (Hb), and shear (Hs)
% stiffness matrices based on classical laminate theory for a single
% isotropic layer.
%
% INPUTS:
%   input.E     : Young's Modulus (Scalar)
%   input.nu    : Poisson's Ratio (Scalar)
%   input.h     : Element Thickness (Scalar)
%   input.kappa : Shear Correction Factor (Scalar, typically 5/6)
%
% OUTPUTS:
%   mat         : Struct containing original inputs plus:
%     .Hm       : [3x3] Membrane Stiffness Matrix
%     .Hb       : [3x3] Bending Stiffness Matrix
%     .Hs       : [2x2] Shear Stiffness Matrix
%     .Dm, Db, Ds : Scalar stiffness moduli

    % 1. UNPACK INPUTS
    % ---------------------------------------------------------------------
    nu    = mat.nu;
    E     = mat.E;
    kappa = mat.kappa;
    h     = sec.h;
    rho   = mat.rho;


    % 2. CALCULATE STIFFNESS MODULI
    % ---------------------------------------------------------------------
    % Membrane Stiffness Modulus (Dm) = E*h / (1-nu^2)
    Dm = (E * h) / (1 - nu^2);
    
    % Bending Stiffness Modulus (Db) = E*h^3 / (12*(1-nu^2))
    Db = (E * h^3) / (12 * (1 - nu^2));
    
    % Shear Stiffness Modulus (Ds) = G*h*kappa
    % Where Shear Modulus G = E / (2*(1+nu))
    Ds = (kappa * E * h) / (2 * (1 + nu));

    % 3. BUILD CONSTITUTIVE MATRICES
    % ---------------------------------------------------------------------
    % Membrane Matrix [3x3] (Plane Stress)
    % Relates strains [ex; ey; gam_xy] to forces [Nx; Ny; Nxy]
    Hm = Dm * [ 1,   nu,         0;
               nu,    1,         0;
                0,    0, (1-nu)/2 ];

    % Bending Matrix [3x3] (Plate Bending)
    % Relates curvatures [kx; ky; kxy] to moments [Mx; My; Mxy]
    Hb = Db * [ 1,   nu,         0;
               nu,    1,         0;
                0,    0, (1-nu)/2 ];

    % Shear Matrix [2x2]
    % Relates shear strains [gam_xz; gam_yz] to shear forces [Qx; Qy]
    Hs = Ds * [ 1, 0;
                0, 1 ];

    Hmb = zeros(3);


    rho_m  = rho * h;
    rho_b  = rho * (h^3) / 12;
    rho_mb = 0;
    rho_fic = rho_b / 1000; % Fictitious drilling inertia for 6th DOF


    prop.rho_m = rho_m;
    prop.rho_b = rho_b;
    prop.rho_mb = rho_mb;
    prop.rho_fic = rho_fic;

    % 4. PACK OUTPUTS
    % ---------------------------------------------------------------------
    prop.nu    = nu;
    prop.E     = E;
    prop.h     = h;
    prop.kappa = kappa;
    prop.mat = mat;
    prop.sec = sec;

    prop.Dm = Dm;
    prop.Db = Db;
    prop.Ds = Ds;
    
    prop.Hm = Hm;
    prop.Hb = Hb;
    prop.Hs = Hs;
    prop.Hmb  = Hmb;
   
end