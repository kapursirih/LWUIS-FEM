% just in case, save the recent result for backup
if exist('recap_table', 'var')
    save("temp_recap_table.mat", 'recap_table');
end

% initialize first
clear; clc; close all;
run('../../CORE/init.m');
%% 1. PARAMETER DEFINITIONS (Easy to see and edit)
range_num_mesh1    = {9 18 36};
range_num_mesh2    = {4 5 12};
range_num_mesh1    = {36};
range_num_mesh2    = {12};
range_normal_type = {'element','average'};

% Grouped Dependent Variables { Element, DOF }
range_elem = {
        'DKMQ24', 6
    'BKWH24', 6
    'DKQ24', 6
    'MITC24', 6
    'BKWH24_RST', 6
    'DKMQ20', 5
    'BKWH20', 5
    'DKQ20', 5
    'MITC20', 5
    'BKWH20_RST', 5

    };


%% 2. GENERATE job (Explicit loops, easy to understand)
fprintf('Generating job list...\n');
count = 0;
for kk = 1:size(range_elem, 1)
    for jj = 1:length(range_normal_type)
        for ii = 1:length(range_num_mesh1)
            count = count + 1;
            % Explicitly map the parameters
            job(count).package_name = range_elem{kk, 1};
            job(count).num_dof      = range_elem{kk, 2};
            job(count).normal_type  = range_normal_type{jj};
            job(count).num_mesh1    = range_num_mesh1{ii};
            job(count).num_mesh2    = range_num_mesh2{ii};

        end
    end
end

fprintf('Total Cases to Run: %d\n', count);

%% 3. EXECUTE LOOP (With built-in safety net!)
FEM_list = cell(count, 1);

for i = 1:count
    % Extract current job
    FEM = job(i);
[FEM.out_En, FEM.out_U1, FEM.out_U2, FEM.out_s, FEM.out_t] = func_loop_wrapper(FEM);

    % Store the final result for this job
    FEM_list{i} = FEM;
end

%% 4. POST-PROCESSING
recap_table = struct2table(cell2mat(FEM_list));
disp(recap_table);

function [out_En, out_U, out_U2, out_s, out_t] = func_loop_wrapper(FEM)

% ELEMENT TYPE
% FEM.package_name = 'DKMQ24';
% FEM.num_dof = 6;         % Degrees of Freedom per node
FEM.elem_name = '';
FEM.coef_fic = 10^-6;
% FEM.normal_type = 'real'; % element, average, adaptive, real
FEM.angle_tol = 45;

% MASS
FEM.rho = 7.9 * 10^(-9);
FEM.mass_type = 'lumped'; % consistent, lumped
FEM.area_type = 'accurate';
FEM.num_modes = 10;

% MATERIAL
FEM.kappa = 5/6;
FEM.E = 1 * 10^7;
FEM.nu = 1/3;
FEM.h = 0.05;
% FEM.E = 29 * 10^6;

% GEOMETRY 
FEM.Lx = 36;
FEM.Ly = 6;
FEM.Lz = 2;
% FEM.h =  0.0032;
% FEM.num_mesh1 = 12;      % Number of elements along Length (L direction)
% FEM.num_mesh2 = 1;       % Number of elements along Width (s direction)

% BOUNDARY CONDITION
switch FEM.num_dof
    case 6
        FEM.fixity_code = ["";"";"";"UVWXYZ"];
    case 5
        FEM.fixity_code = ["";"";"";"UVW12"];
end

% GENERATE GEOMETRY AND BOUNDARY CONDITION
[FEM,geom,bc]=func_shell_sect_C(FEM);

% MATERIAL
% mat-1
prop.mat(1).label = 'isotrop';
prop.mat(1).E = FEM.E;
prop.mat(1).nu = FEM.nu;
prop.mat(1).kappa = FEM.kappa;
prop.mat(1).rho = FEM.rho;

% sec-1
prop.sec(1).label  = 'Shell';
prop.sec(1).h = FEM.h;

% constitutive-1
prop.constitutive(1)= func_mat_isotrop(prop.mat(1),prop.sec(1));

% assign constitutive-1 to all ID (isotrop)
prop.assignID = ones(FEM.num_elems, 1);

% FORCES
geom.xyz_A = [36, 0, 0];
[ID_A] = func_locate_node(geom.xyz_A, geom.xyz);
force_P= zeros(1,FEM.num_dof); 
force_P(2) = 50;
force.nodal=[ID_A, force_P]; % body force on dof 1,2,3,..
force.body=[zeros(1, FEM.num_dof)]; % body force on dof 1,2,3,..

% LOCAL AXES METHOD
% 1 = element side, option: 1 = side 1-2, 2 = side 1-4
% 2 = axis plane, option: 1 = XZ, 2 = YZ, 3 = XY
% 3 = global axis paralel, option: 1= X axis, 2 = Y axis, 3 = Z axis
FEM.t_method = 3; FEM.t_option = 1;

% NORMAL VECTOR METHOD
geom = func_calc_normals(FEM, geom);

% RUN THE MODULE ANALYSIS
% [~, res1] = module_vibration(FEM, geom, bc, prop);
% [glob, geom] = module_rigidbody(FEM, geom, bc, prop);
[glob, geom] = module_static_energy_new(FEM, geom, bc, prop, force);
[geom] = module_stress_resultant(FEM, geom, glob, prop);

% RESULT
out_En = [geom.En geom.En_c]; % energy
out_U = [geom.U_nodal(ID_A,1:5)]; % % component of energy 
if FEM.num_dof == 6
    out_U(6) = geom.U_nodal(ID_A,6);
else
    out_U(6) = 0; % for consistent result, column-6 on 5dof result will be 0 
end

out_t = [geom.time_assembly, geom.time_solver]; % time computation


end