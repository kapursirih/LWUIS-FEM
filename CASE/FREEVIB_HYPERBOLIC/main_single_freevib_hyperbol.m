% case   : Simply supported (SS) under uniform loading of a sandwich plate.
% ref    : sect. 10.1, paper by Katili et al (2018) Shear deformable shell element DKMQ24 for composite structures
% update : [4/3/2026] running ulang kasus square dengan program terbaru

%% 0. initialization Setup
clc;
fprintf('\n============================================================\n');
fprintf('LWUIS-FEM\n[Loop Wrapper User Interface System for FEM]\n');
fprintf('created by susilo widyatmoko\n');
fprintf('============================================================\n\n');
% just in case, save the recent result for backup
if exist('recap_table', 'var')
    fprintf('Recent result is existed.\n');
    temp_filename = "temp_recap_table.mat";
    save(temp_filename, 'recap_table');
    fprintf('file is temporarily saved to %s for backup.\n\n', temp_filename);
end

% Clear the variable, and close all window
clear; close all; format short;

% =========================================================================
% PATH SETUP (Added for new folder structure)
% Tell MATLAB to go up two folders (../../) to find the CORE engine
addpath(genpath('../../CORE'));
% =========================================================================


% Prompt user to load external core libraries/paths if necessary
resp = questdlg("Do you want to initialize the core program?", ... % The question
    'Confirm Action', ...                          % Dialog box title
    'Yes', 'No', 'Yes');                           % Button 1, Button 2, Default button
switch resp
    case 'Yes'
        if exist('../../CORE/init.m', 'file')
            run('../../CORE/init.m');
        else
            warning('CORE/init.m not found. Proceeding without initialization.');
        end
end

% STRUCTURE GEOMETRY AND BOUNDARY
% structure geometry
FEM.package_name = 'BKWH24';
FEM.num_dof =6;
FEM.elem_name = '';
FEM.coef_fic = 10^-3;
FEM.normal_type = 'element'; % element, average, adaptive, real
FEM.a = 50;
FEM.b   = 0;
FEM.mass_type = 'lumped';
FEM.area_type = 'accurate';
FEM.num_mesh = 1;
FEM.nu = 0.4;
FEM.kappa = 5/6;
FEM.h = 0.8;
FEM.E = 28500;
FEM.rho = 1;
FEM.angle_tol = 45; % for adapt type



% structure boundary
switch FEM.num_dof
    case 6
        FEM.fixity_code = ["";"";"";""];
        
    case 5
        FEM.fixity_code = ["";"";"";""];
end
% generate a structure geometry
[FEM,geom,bc]=func_hyperbol_square(FEM);


% MATERIAL CONSTITUTIVE
% material 1
prop.mat(1).label = 'isotrop';
prop.mat(1).E = FEM.E;
prop.mat(1).nu = FEM.nu;
prop.mat(1).kappa = FEM.kappa;
prop.mat(1).rho = 1;

% section 1
prop.sec(1).label  = 'Shell';
prop.sec(1).h = FEM.h;


% assign material 1 and section 1 to const.1
prop.constitutive(1)= func_mat_isotrop(prop.mat(1),prop.sec(1));

% apply const.1 to all number of element.
prop.assignID = ones(FEM.num_elems, 1);

% FORCES

% LOCAL AXES METHOD
% 1 = element side, option: 1 = side 1-2, 2 = side 1-4
% 2 = axis plane, option: 1 = XZ, 2 = YZ, 3 = XY
% 3 = global axis paralel, option: 1= X axis, 2 = Y axis, 3 = Z axis
FEM.t_method = 2;
FEM.t_option = 1;

% NORMAL VECTOR METHOD
geom = func_calc_normals(FEM, geom);

% RUN THE MODULE ANALYSIS
[res_vib, geom, glob] = module_vibration(FEM, geom, bc, prop);
% [geom, post] = module_stress_recovery_new(FEM, geom, glob, prop);

% NORMALIZE RESULT
norm_coef = 1; % for uniform load
%{
% coefficients for normalization
norm_coef = 1; % for uniform load

% archived normalisation factor
% norm for ortho default
norm_coef = 1000 * mat.E_T_ref * mat.h^3 / FEM.L^4; % for uniform load

% norm for ortho default
norm_coef = mat.G_LT(2)/mat.h;

% norm for ortho pagano
S = 2*FEM.L/FEM.h;
Q = 4 * mat.G_LT_ref + (mat.E_L_ref + mat.E_T_ref * (1 + 2 * mat.nu_TZ_ref))/(1-mat.nu_LT_ref * mat.nu_TL_ref);
norm_coef = pi^4 * Q / (12 * S^4 * FEM.h);
%}

% how to get the node ID
% euler :
% xyz_target = [0.5, FEM.R, 0];
% ID = func_locate_node(xyz_target, geom.xyz);
% lagrange: 
% ID = geom.node_map(:,1);
% res.ID = geom.node_map(:,end);

% extract the displacement of the node ID
% res.val(1,1:3) = mean(geom.U_nodal(res.ID, 1:3 ),1) * norm_coef;


