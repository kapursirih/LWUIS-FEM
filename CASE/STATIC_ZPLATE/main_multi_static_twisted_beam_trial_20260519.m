% just in case, save the recent result for backup
if exist('recap_table', 'var')
    save("temp_recap_table.mat", 'recap_table');
end

% initialize first
clear; clc; close all;
run('../../CORE/init.m');
%% 1. PARAMETER DEFINITIONS (Easy to see and edit)
range_num_mesh1    = {4 8 16 20 40 80};
range_num_mesh2    = {4 4 8  8  16 32};
range_normal_type = {'element','average'};

% Grouped Dependent Variables { Element, DOF }
range_elem = {
    'DKMQ20', 5
    'BKWH20', 5
    'DKQ20', 5
    'MITC20', 5
    'BKWH20_RST', 5
    'DKMQ24', 6
    'BKWH24', 6
    'DKQ24', 6
    'MITC24', 6
    'BKWH24_RST', 6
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

function [out_En, out_U1, out_U2, out_s, out_t] = func_loop_wrapper(FEM)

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
FEM.E = 2.1 * 10^11;
FEM.nu = 0.3;
FEM.h = 0.1;
% FEM.E = 29 * 10^6;

% GEOMETRY 
FEM.Lx = 10;
FEM.Ly = 2;
FEM.Lz = 1;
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


% GENERATE A STRUCTURE GEOMETRY
[FEM,geom,bc]=func_shell_sect_Z(FEM);


% REPLACE THE BOUNDARY CONDITION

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

% 6. FORCES (force)
force.nodal =[];

fz = 6 * 10^5;
xyz_start = [10,  1, 0];
xyz_end = [10,  1, 1];
load_dof = zeros(1,FEM.num_dof);
load_dof(3) = fz;
line_load = apply_nodal_line_load(geom.xyz, xyz_start, xyz_end, load_dof);
force.nodal =[force.nodal; line_load];

fz = -6 * 10^5;
xyz_start = [10, -1, 0];
xyz_end = [10, -1, -1];
load_dof = zeros(1,FEM.num_dof);
load_dof(3) = fz;
line_load = apply_nodal_line_load(geom.xyz, xyz_start, xyz_end, load_dof);
force.nodal =[force.nodal; line_load];

force.body=[zeros(1, FEM.num_dof)]; % body force on dof 1,2,3,..
force.edge=[1 2 zeros(1, FEM.num_dof)]; % distributed force on dof 1,2,3...


% LOCAL AXES METHOD
% 1 = element side, option: 1 = side 1-2, 2 = side 1-4
% 2 = axis plane, option: 1 = XZ, 2 = YZ, 3 = XY
% 3 = global axis paralel, option: 1= X axis, 2 = Y axis, 3 = Z axis
FEM.t_method = 3;
FEM.t_option = 1;

% NORMAL VECTOR METHOD
geom = func_calc_normals(FEM, geom);

% RUN THE MODULE ANALYSIS
% [~, res1] = module_vibration(FEM, geom, bc, prop);
% [glob, geom] = module_rigidbody(FEM, geom, bc, prop);
[glob, geom] = module_static_energy_new(FEM, geom, bc, prop, force);
[geom] = module_stress_resultant(FEM, geom, glob, prop);


xyz_target = [2.5, -1, -1 %point A
    2.5,  0, 0; %point B
    10,  1, 1; %point C
    10, 0, 0;
    ];

% get the node ID
ID = func_locate_node(xyz_target, geom.xyz); 

% get the result
out_En = [geom.En geom.En_c]; % energy
out_U1 = [geom.U_nodal(ID(3),1:5)]; % % component of energy 

if FEM.num_dof == 6
    out_U1(6) = geom.U_nodal(ID(3),6);
else
    out_U1(6) = 0; % for consistent result, column-6 on 5dof result will be 0 
end

out_U2 = [geom.U_nodal(ID(4),1:5)]; % % component of energy 

if FEM.num_dof == 6
    out_U2(6) = geom.U_nodal(ID(4),6);
else
    out_U2(6) = 0; % for consistent result, column-6 on 5dof result will be 0 
end

out_s = [geom.s_nodal(ID(1),1), geom.s_nodal(ID(2),1)]/(FEM.h * 10^6); % only the result Sx
out_t = [geom.time_assembly, geom.time_solver, geom.time_stress]; % time computation


end