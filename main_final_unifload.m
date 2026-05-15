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

% Prompt user to load external core libraries/paths if necessary
resp = questdlg("Do you want to initialize the core program?", ... % The question
    'Confirm Action', ...                          % Dialog box title
    'Yes', 'No', 'Yes');                           % Button 1, Button 2, Default button
switch resp
    case 'Yes'
        if exist('CORE/init.m', 'file')
            run('CORE/init.m');
        else
            warning('CORE/init.m not found. Proceeding without initialization.');
        end
end

%% 1. PARAMETER DEFINITIONS
range_coef_fic    = [1e-3];
range_normal_type = {'ril', 'avg', 'adapt', 'ele'};


range_elem       = {
    'DKMQ24', 6    

    % 'DKMQ20', 5
    % 'BKWH24', 6
    % 'BKWH20', 5
    % 'MITC24', 6
    % 'MITC20', 5
    };
range_h          = [0.1];

range_lamina     = {'isotrop'};
range_mesh1      = [80];   % Mesh division densities
range_mesh2      = [32];   % Mesh division densities


% Dependent arrays (linked to range_lamina index)
range_kappa = {[5/6]};
range_h_ratio = {[1]};
range_C_list = {[1]}; % C weaker factor
range_tt_list = {[0]};

%% 2. GENERATE JOB LIST (FLATTEN LOOPS)
% struct array 'jobs' where each entry is one analysis case.
fprintf('Generating job list...\n');
jobs = struct([]);
count = 0;
for coef = range_coef_fic
    for n_type = range_normal_type
        for idx_elem = 1:size(range_elem,1)
            elem_name = range_elem{idx_elem,1};
            num_dof   = range_elem{idx_elem,2};
            for idx_h = 1:length(range_h)
                for idx_lam = 1:length(range_lamina)
                    for idx_mesh = 1:length(range_mesh1)
                        count = count + 1;

                        % Store parameters for this specific run
                        jobs(count).coef_fic    = coef;
                        jobs(count).normal_type = n_type{:};
                        jobs(count).elem_name   = elem_name;
                        jobs(count).num_dof     = num_dof;
                        jobs(count).h           = range_h(idx_h);
                        jobs(count).lamina_name = range_lamina{idx_lam};
                        jobs(count).kappa       = range_kappa{idx_lam};
                        jobs(count).h_list      = range_h_ratio{idx_lam} * range_h(idx_h);
                        jobs(count).C_list      = range_C_list{idx_lam};
                        jobs(count).tt_list     = range_tt_list{idx_lam};
                        jobs(count).num_mesh1   = range_mesh1(idx_mesh);
                        jobs(count).num_mesh2   = range_mesh2(idx_mesh);
                    end
                end
            end
        end
    end
end

fprintf('\n============================================================\n');
fprintf('RUNNING START\n');
total_steps = count;
fprintf('Total Cases to Run: %d\n', total_steps);
fprintf('============================================================\n');


%% 3. EXECUTION LOOP
useParallel = questdlg("Do you want to use paralel computing?", ... % The question
    'Confirm Action', ...                          % Dialog box title
    'Yes', 'No', 'No');
switch useParallel
    case 'Yes'
        if isempty(gcp('nocreate'))
            parpool;
        end
        poolObj = gcp(); % Get the current pool

        total_timer = tic;
        results_list = cell(total_steps, 1);
        parfor i = 1:total_steps
            % 2. Setup Local FEM Structure (Isolated to this worker)
            FEM = struct();
            FEM.coef_fic     = jobs(i).coef_fic;
            FEM.normal_type  = jobs(i).normal_type;
            FEM.package_name = jobs(i).elem_name;
            FEM.elem_name    = jobs(i).elem_name;
            FEM.h            = jobs(i).h;
            FEM.num_mesh1    = jobs(i).num_mesh1;
            FEM.num_mesh2    = jobs(i).num_mesh2;
            FEM.lamina_name  = jobs(i).lamina_name;
            FEM.kappa        = jobs(i).kappa;
            FEM.h_list       = jobs(i).h_list;
            FEM.C_list       = jobs(i).C_list;
            FEM.tt_list      = jobs(i).tt_list;
            FEM.num_dof      = jobs(i).num_dof;

            % 3. Run Analysis
            loop_tic = tic;
            fprintf('[%02d/%d] %-8s | %d |... ', i, total_steps, FEM.elem_name, FEM.num_mesh1);
            [res, geom, ~, mat, ~] = func_loop_wrapper(FEM);
            loop_time = toc(loop_tic);
            fprintf('Done (%.3fs)\n', loop_time);

            % Store results directly into a structure with descriptive field names
            % These field names WILL become your table headers automatically.
            out             = struct();
            out.Element     = string(FEM.elem_name);
            out.Normal_Type = string(FEM.normal_type);
            out.Coef_Fic    = FEM.coef_fic;
            out.Lamina      = FEM.lamina_name;
            out.h           = mat.h;
            out.N_Mesh1     = FEM.num_mesh1;
            out.N_Mesh2     = FEM.num_mesh2;
            out.En          = geom.En;
            out.En_part     = geom.En_c / geom.En; % m, b, s, mb
            out.Result      = res.val;
            out.Time_Assm   = res.time_assembly;
            out.Time_Slv    = res.time_solver;
            out.Time_Loop   = loop_time;

            % Sliced assignment
            results_list{i} = out;
        end
    case 'No'
        % If not using parallel, ensure any existing pool is ignored
        poolObj = [];
        total_timer = tic;
        results_list = cell(total_steps, 1);
        for i = 1:total_steps
            % 2. Setup Local FEM Structure (Isolated to this worker)
            FEM = struct();
            FEM.coef_fic     = jobs(i).coef_fic;
            FEM.normal_type  = jobs(i).normal_type;
            FEM.package_name = jobs(i).elem_name;
            FEM.elem_name    = jobs(i).elem_name;
            FEM.h            = jobs(i).h;
            FEM.num_mesh1    = jobs(i).num_mesh1;
            FEM.num_mesh2    = jobs(i).num_mesh2;
            FEM.lamina_name  = jobs(i).lamina_name;
            FEM.kappa        = jobs(i).kappa;
            FEM.h_list       = jobs(i).h_list;
            FEM.C_list       = jobs(i).C_list;
            FEM.tt_list      = jobs(i).tt_list;
            FEM.num_dof      = jobs(i).num_dof;

            % 3. Run Analysis
            loop_tic = tic;
            fprintf('[%02d/%d] %-8s | %d |... ', i, total_steps, FEM.elem_name, FEM.num_mesh1);
            [res, geom, ~, mat, ~] = func_loop_wrapper(FEM);
            loop_time = toc(loop_tic);
            fprintf('Done (%.3fs)\n', loop_time);

            % Store results directly into a structure with descriptive field names
            % These field names WILL become your table headers automatically.
            out             = struct();
            out.Element     = string(FEM.elem_name);
            out.Normal_Type = string(FEM.normal_type);
            out.Coef_Fic    = FEM.coef_fic;
            out.Lamina      = FEM.lamina_name;
            out.h           = mat.h;
            out.N_Mesh1     = FEM.num_mesh1;
            out.N_Mesh2     = FEM.num_mesh2;
            out.En          = geom.En;
            out.En_part     = geom.En_c / geom.En; % m, b, s, mb
            out.Result      = res.val;
            out.Time_Assm   = res.time_assembly;
            out.Time_Slv    = res.time_solver;
            out.Time_Loop   = loop_time;

            % Sliced assignment
            results_list{i} = out;
        end
end


%% 4. POST-PROCESSING
fprintf('\n============================================================\n');
fprintf('RUNNING COMPLETE\n');
fprintf('Total Execution Time: %.2f seconds\n', toc(total_timer));
fprintf('============================================================\n\n');
recap_table = struct2table(cell2mat(results_list));
timestamp = string(datetime('now', 'Format', 'yyyy-MM-dd_HH-mm'));
filename = "recap_table_" + timestamp + ".mat";

% Prompt user to load external core libraries/paths if necessary
resp = questdlg("Do you want to save the result?", ... % The question
    'Confirm Action', ...                          % Dialog box title
    'Yes', 'No', 'No');                           % Button 1, Button 2, Default button
switch resp
    case 'Yes'
        save(filename, 'recap_table');
        fprintf('Result saved to %s\n', filename);
end
commandwindow
disp(recap_table);


%% 5. FUNCTIONS
function [res, geom, bc, mat, force] = func_loop_wrapper(FEM)
% description:
% a single core FEM program
%
% Input:
%   FEM - Structure containing current iteration parameters
%
% Output:
%   res   - Result structure containing displacement values
%   geom  - Geometry structure (nodes, connectivity, normals)
%   bc    - Boundary conditions
%   mat   - Material properties
%   force - Load vectors

% BOUNDARY CONDITION
FEM.Lx = 10;
FEM.Ly = 2;
FEM.Lz = 1;
switch FEM.num_dof
    case 6
FEM.fixity_code = ["";"";"";"UVWXYZ"];
FEM.corner_fixity_code = ["UVWXYZ";"";"";"UVWXYZ"];
    case 5
        FEM.fixity_code = ["";"";"";"UVW12"];
FEM.corner_fixity_code = ["UVW12";"";"";"UVW12"];
end
FEM.t_ref = [1 0 0];

% generate a structure geometry
[geom,bc,res]=func_shell_sect_Z(FEM);

% MATERIAL ORTHOTROP
%{
mat.E_L_ref = 25;
mat.E_T_ref = 1;
mat.nu_LT_ref = 0.25;
mat.nu_TZ_ref = 0.25;
mat.G_LT_ref = 0.5;
mat.G_TZ_ref = 0.2;

mat.h_list = FEM.h_list;
mat.kappa = FEM.kappa;
mat.tt_list = FEM.tt_list;
mat.C_list = FEM.C_list;
mat = func_mat_sandwich_ortho(mat);
%}

% MATERIAL ISOTROP
% %{
mat.E = 2.1 * 10^11;
mat.h = FEM.h;
mat.nu = 0.3;
mat.kappa = FEM.kappa;
[mat]=func_mat_isotrop(mat); %generate material
%}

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



%{
fz = 6 * 10^5;
xyz_target = [10,  1, 1; 10, -1, -1];
force_target = zeros(size(xyz_target,1),FEM.num_dof);
force_target(:,3) = [ fz; -fz];
ID = func_locate_node(xyz_target, geom.xyz);
force.nodal=[ID force_target];
force.body=[zeros(1, FEM.num_dof)]; % body force on dof 1,2,3,..
force.edge=[1 2 zeros(1, FEM.num_dof)]; % distributed force on dof 1,2,3...
%}


angle_tolerance = 25;
geom = func_calc_normals(geom, angle_tolerance);

% 4. Adjust Coefficient based on Bending Stiffness (D_ben)
% FEM.coef_fic = FEM.coef_fic * mat.H_LL;
FEM.coef_fic = FEM.coef_fic * mat.Db;

[glob, geom] = module_static_energy_new(FEM, geom, bc, mat, force);
[geom, post] = module_stress_recovery_new(FEM, geom, glob, mat);


% normalization result factor
norm_coef = 1; % for uniform load

% archived norm
% norm for ortho default
% norm_coef = 1000 * mat.E_T_ref * mat.h^3 / FEM.L^4; % for uniform load
%
% norm for ortho default
% norm_coef = mat.G_LT(2)/mat.h;
%
% norm for ortho pagano
% S = 2*FEM.L/FEM.h;
% Q = 4 * mat.G_LT_ref + (mat.E_L_ref + mat.E_T_ref * (1 + 2 * mat.nu_TZ_ref))/(1-mat.nu_LT_ref * mat.nu_TL_ref);
% norm_coef = pi^4 * Q / (12 * S^4 * FEM.h);


% 6. Extract Specific Nodal Result (based on xyz_target)
xyz_target = [2.5, -1, -1 %point A
    2.5,  0, 0; %point B
    10,  1, 1; %point C
    ];

% Locate all target nodes (res.ID will now be an array, e.g., [7; 15])
res.ID = func_locate_node(xyz_target, geom.xyz);

% Extract displacements for all located nodes
res.val(1,1:3) = geom.U_nodal(res.ID(3), (1:3) ) * norm_coef;
res.time_assembly = geom.time_assembly;
res.time_solver = geom.time_solver;

% Loop through each identified node to print its specific stress table
    num_node = length(res.ID);
    stress_node = zeros(num_node, 8);
for i = 1:length(res.ID)
    current_node = res.ID(i); % Isolate the single node for this loop iteration

    % 1. Find which elements connect to THIS specific node
    [elem_ids, local_idxs] = find(geom.conn == current_node);

    % 2. Display the headers for THIS node
    fprintf('\n--- Stresses at Global Node %d ---\n', current_node);
    fprintf('Elem ID | Local Node |     Nxx     |     Nyy     |     Nxy     |     Mxx     |     Myy     |     Mxy     |\n');
    fprintf('----------------------------------------------------------------------------------------------------------\n');

    num_conn = length(elem_ids);
    stress_elem = zeros(num_conn, 8); % Reset and preallocate for this node
    for k = 1:num_conn
        e_id = elem_ids(k);       % The specific element
        loc_idx = local_idxs(k);  % The row inside the 4x8 stress matrix

        % Extract the specific 1x8 stress vector
        stress_elem(k,:) = post.stress_elem{e_id}(loc_idx, :);

        % Print the elemental results
        fprintf('  %4d  |      %d     | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f |\n', ...
            e_id, loc_idx, ...
            stress_elem(k,1), stress_elem(k,2), stress_elem(k,3), ...
            stress_elem(k,4), stress_elem(k,5), stress_elem(k,6));
    end

    % --- Formatted Nodal Average Printout ---
    stress_node(i,:) = post.stress_nodal(current_node,:);
    fprintf('----------------------------------------------------------------------------------------------------------\n');
    fprintf('  AVG   |      -     | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f |\n', ...
        stress_node(i,1), stress_node(i,2), stress_node(i,3), ...
        stress_node(i,4), stress_node(i,5), stress_node(i,6));
    fprintf('----------------------------------------------------------------------------------------------------------\n');
end
fprintf('\n'); % Add a final blank line for cleanliness

res.val(1,4:5) = post.stress_nodal(res.ID(1:2), 1) * norm_coef/mat.h;

% run("singleplot.m")
end