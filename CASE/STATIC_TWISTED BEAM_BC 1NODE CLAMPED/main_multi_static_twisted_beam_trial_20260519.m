% just in case, save the recent result for backup
if exist('recap_table', 'var')
    save("temp_recap_table.mat", 'recap_table');
end

% initialize first
clear; clc; close all;
run('../../CORE/init.m');
%% 1. PARAMETER DEFINITIONS (Easy to see and edit)
range_num_mesh1    = {1, 6, 12, 12, 24, 24};
range_num_mesh2    = {1, 1, 1,  2,  2,  4};

range_h       = {0.0032, 0.32};
range_data = {10^3  0    0.32;     % Load Px, Load Pz, Thickness h
                0     10^3 0.32;
                10^-3 0    0.0032;
                0 10^-3    0.0032};


range_normal_type = {'real','element','average'};

% Grouped Dependent Variables { Element, DOF }
range_elem = {'DKMQ24', 6
              'BKWH24', 6
              'DKMQ20', 5
              'BKWH20', 5
              'BKWH24_RST', 6
              'BKWH20_RST', 5};

range_mat_data = {29*10^6, 0.22
                  21*10^4, 0.3};

%% 2. GENERATE job (Explicit loops, easy to understand)
fprintf('Generating job list...\n');
count = 0;
for mm = 1:size(range_elem, 1)
    for ll = 1:length(range_normal_type)
        for kk = 1:length(range_mat_data)
            for jj = 1:length(range_data)
                for ii = 1:length(range_num_mesh1)
                    count = count + 1;
                    % Explicitly map the parameters
                    job(count).package_name = range_elem{mm, 1};
                    job(count).num_dof      = range_elem{mm, 2};
                    job(count).normal_type  = range_normal_type{ll};
                    job(count).E            = range_mat_data{kk,1};
                    job(count).nu           = range_mat_data{kk,2};
                    job(count).load_Px      = range_data{jj,1};
                    job(count).load_Pz      = range_data{jj,2};
                    job(count).h            = range_data{jj,3};
                    job(count).num_mesh1    = range_num_mesh1{ii};
                    job(count).num_mesh2    = range_num_mesh2{ii};

                end
            end
        end
    end
end
fprintf('Total Cases to Run: %d\n', count);

%% 3. EXECUTE LOOP (With built-in safety net!)
FEM_list = cell(count, 1);

for i = 1:count
    % Extract current job
    FEM = job(i);
    [FEM.out1, FEM.out2]  = func_loop_wrapper(FEM);

    % Store the final result for this job
    FEM_list{i} = FEM;
end

%% 4. POST-PROCESSING
recap_table = struct2table(cell2mat(FEM_list));
disp(recap_table);

function [out1, out2] = func_loop_wrapper(FEM)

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
% FEM.nu = 0.3;
% FEM.E = 210000;
% FEM.nu = 0.22;
% FEM.E = 29 * 10^6;

% GEOMETRY 
FEM.b = 1.1;             % Width of the plate
FEM.L = 12;              % Length of the plate
% FEM.h =  0.0032;
% FEM.num_mesh1 = 12;      % Number of elements along Length (L direction)
% FEM.num_mesh2 = 1;       % Number of elements along Width (s direction)

% BOUNDARY CONDITION
% Usually for twisted beams, Side 4 (root) is fully clamped (UVWXYZ)
FEM.fixity_code = [""; ""; ""; ""];

% GENERATE A STRUCTURE GEOMETRY
[FEM,geom,~]=func_twisted_beam(FEM);

% REPLACE THE BOUNDARY CONDITION
bc=[];
bc.fixity = [1 1 1 1 1 1 1];

% MATERIAL CONSTITUTIVE
% mat-1
prop.mat(1).label = 'isotrop';
prop.mat(1).E = FEM.E;
prop.mat(1).nu = FEM.nu;
prop.mat(1).kappa = FEM.kappa;
prop.mat(1).rho = FEM.rho;

% sec-1
prop.sec(1).label  = 'Shell';
prop.sec(1).h = FEM.h;

% link mat-1 and sec-1 on const-1
prop.constitutive(1)= func_mat_isotrop(prop.mat(1),prop.sec(1));

% apply const-1 to all element.
prop.assignID = ones(FEM.num_elems, 1);

% FORCES
xyz_start = [-0.55, 12, 0];
xyz_end = [0.55, 12, 0];
load_dof = zeros(1, FEM.num_dof);
load_dof(1) = FEM.load_Px;
load_dof(3) = FEM.load_Pz;
tol = 1e-6;
force.nodal = apply_nodal_line_load(geom.xyz, xyz_start, xyz_end, load_dof/FEM.b, tol);
force.body = [];

% LOCAL AXES METHOD
% 1 = element side, option: 1 = side 1-2, 2 = side 1-4
% 2 = axis plane, option: 1 = XZ, 2 = YZ, 3 = XY
% 3 = global axis paralel, option: 1= X axis, 2 = Y axis, 3 = Z axis
FEM.t_method = 2;
FEM.t_option = 1;

% NORMAL VECTOR METHOD
geom = func_calc_normals(FEM, geom);

% RUN THE MODULE ANALYSIS
% [~, res1] = module_vibration(FEM, geom, bc, prop);
% [glob, geom] = module_rigidbody(FEM, geom, bc, prop);
[~, res2] = module_static_energy_new(FEM, geom, bc, prop, force);


% get the output
ID = func_locate_node(xyz_start, geom.xyz);
out1=zeros(1,6);
out1(1:FEM.num_dof) = res2.U_nodal(ID,:);

out2 = res2.cond_K;



end