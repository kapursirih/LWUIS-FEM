
%% 0. INITIALIZE

if exist('recap_table', 'var')
    save("temp_recap_table.mat", 'store_table');
end
clear; clc; close all;
run('../../CORE/init.m');

%% 1. PARAMETER OF MULTI-RUN

range_num_mesh1    = {4, 8, 16, 32, 64};
range_num_mesh2    = {4, 8, 16, 32, 64};
range_normal_type = {'element','average', 'real'};
range_elem = {
    'DKMQ24', 6
    'BKWH24', 6
    'DKQ24', 6
    % 'MITC24', 6
    % 'BKWH24_RST', 6
    'DKMQ20', 5
    'BKWH20', 5
    'DKQ20', 5
    % 'MITC20', 5
    % 'BKWH20_RST', 5
    };
range_h = {1/10000 1/1000 1/100};

%% 2. GENERATE DATA INPUT 

fprintf('Generating job list...\n');
idx = 0;
for ii = 1: length(range_h)
    for jj = 1:size(range_elem, 1)
        for kk = 1:length(range_normal_type)
            for ll = 1:length(range_num_mesh1)
                idx = idx + 1;
                store_in(idx).package_name = range_elem{jj, 1};
                store_in(idx).num_dof      = range_elem{jj, 2};
                store_in(idx).normal_type  = range_normal_type{kk};
                store_in(idx).num_mesh1    = range_num_mesh1{ll};
                store_in(idx).num_mesh2    = range_num_mesh2{ll};
                store_in(idx).h            = range_h{ii};

            end
        end
    end
end
fprintf('Total Cases to Run: %d\n', idx);

%% 3. EXECUTE MULTI LOOP PROCESSING

% preallocate for result
store_out = cell(idx, 1);

for idx = 1:idx
    % Extract current job
    store = store_in(idx);
    % run a process
    [store.out_En, store.out_U1, store.out_t] ...
        = single_run(store);
    % Store the final result for this job
    store_out{idx} = store;
end

%% 4. RECAP RESULT

store_table = struct2table(cell2mat(store_out));
disp(store_table);

%% SINGLE RUN PROCESSING

function [out_En, out_U, out_t] = single_run(FEM)

% ELEMENT TYPE
% -------------------------------------------------------------------------
FEM.elem_name = '';
FEM.coef_fic = 10^-6;
FEM.angle_tol = 45;

% MASS (not used on static)
% -------------------------------------------------------------------------
% FEM.rho = 7.9 * 10^(-9);
% FEM.mass_type = 'lumped'; % consistent, lumped
% FEM.area_type = 'accurate';
% FEM.num_modes = 10;

% GEOMETRY
% -------------------------------------------------------------------------
FEM.L = 1;
FEM.R = 1;
% FEM.Lb = FEM.L / 2;
FEM.Lb = 0.5 * FEM.h ^ 0.5;

% 1. GEOMETRY AND BOUNDARY CONDITION
switch FEM.num_dof
    case 6
FEM.fixity_code = ["";"WXY";"VXZ"; "UYZ"]; % AB - BC - CD - DA for 6DOF
    case 5
FEM.fixity_code = ["";"W2";"V1"; "U2"]; % AB - BC - CD - DA for 5DOF
end

% GENERATE GEOMETRY AND BOUNDARY CONDITION
[FEM,geom, bc]=func_cylindrical_gradedmesh(FEM);


% MATERIAL
% ----------------------------------------------------------------------
% mat-1
prop.mat(1).label = 'isotrop';
prop.mat(1).E = 1 * 2 * 10^5;
prop.mat(1).nu = 1/3;
prop.mat(1).kappa = 5/6;
% prop.mat(1).rho = FEM.rho;

% sec-1
prop.sec(1).label  = 'Shell';
prop.sec(1).h = FEM.h;

% constitutive-1
prop.constitutive(1)= func_mat_isotrop(prop.mat(1),prop.sec(1));

% assign constitutive-1 to all ID (isotrop)
prop.assignID = ones(FEM.num_elems, 1);

% FORCES
% -------------------------------------------------------------------------
FEM.f0 = 1;
% [~,F_nodal] = func_plate_sinusforce_ele(FEM,geom);
[~,F_nodal] = func_plate_sinusforce_ril(FEM,geom);


force.nodal=[(1:size(geom.xyz,1)).' F_nodal];
force.body=[zeros(1, FEM.num_dof)]; % body force on dof 1,2,3,..



% NORMAL VECTOR
% -------------------------------------------------------------------------
% method of local axis
% 1 = element side, option: 1 = side 1-2, 2 = side 1-4
% 2 = axis plane, option: 1 = XZ, 2 = YZ, 3 = XY
% 3 = global axis paralel, option: 1= X axis, 2 = Y axis, 3 = Z axis
FEM.t_method = 1; FEM.t_option = 1;

% generate normal vector based on defined method
geom = func_calc_normals(FEM, geom);

% INSTANT HELP
% -------------------------------------------------------------------------
% how to get the ID of the node based on geometry
% [ID] = func_locate_node(geom.xyz_A, geom.xyz);
% how to get the ID of the node based on keypoint ID
% [ID]=func_IDloc(IDmap,typeloc)

% MODULE ANALYSIS
% -------------------------------------------------------------------------
% eigen with mass matrix
% [~, res1] = module_vibration(FEM, geom, bc, prop);

% eigen with identity matrix
% [glob, geom] = module_rigidbody(FEM, geom, bc, prop);

% static analysis (displacement and energy)
[glob, geom] = module_static_energy_new(FEM, geom, bc, prop, force);

% static analysis (stress)
% [geom] = module_stress_resultant(FEM, geom, glob, prop);

% RESULT
% -------------------------------------------------------------------------
out_En = [geom.En geom.En_c]; % energy
IDloc = 'A';
[ID]=func_IDloc(geom.node_map,IDloc);
out_U = [geom.U_nodal(ID,1:5)]; % % component of energy 
if FEM.num_dof == 6
    out_U(6) = geom.U_nodal(ID,6);
else
    out_U(6) = 0; % for consistent result, column-6 on 5dof result will be 0 
end

out_t = [geom.time_assembly, geom.time_solver]; % time computation

% PLOT (FOR CHECKING)
% -------------------------------------------------------------------------
% trisurf(geom.conn, geom.xyz(:,1),geom.xyz(:,2),geom.xyz(:,3)); % plot result
% axis equal
end