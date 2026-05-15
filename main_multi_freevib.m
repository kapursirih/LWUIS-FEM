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

%% 1. PARAMETER DEFINITIONS (INPUT)
range_coef_fic    = [1e-6];
% range_normal_type = {'ril', 'avg', 'adapt', 'ele'};
range_normal_type = {'ril', 'ele', 'avg', 'adapt'};
range_elem       = {
    % 6 DOF
    'DKMQ24', 6;
    'BKWH24', 6;
    'MITC24', 6;
    'DKQ24', 6;
    % 5DOF
    'DKMQ20', 5;
    'BKWH20', 5;
    'MITC20', 5;
    'DKQ20', 5
    };
range_h          = [2];
range_mesh1      = [2  4  8  16 32  ];   % Mesh division densities
range_mesh2      = [12 24 48 96 192 ];   % Mesh division densities
range_mesh1      = [4];   % Mesh division densities
range_mesh2      = [24];   % Mesh division densities


% Dependent arrays (linked to range_lamina index)
range_lamina     = {'thick'};
range_kappa = {5/6};
range_nu = {0.3};
range_h_ratio = {1};
range_C_list = {1}; % C weaker factor
range_tt_list = {0};

% --- ANALYSIS CONTROL PANEL ---
analysis = struct();
analysis.static    = true;  % Run static displacement
analysis.energy    = true;  % Calculate strain energy / error indicators
analysis.reaction  = false; % Calculate support reaction forces
analysis.stress    = false; % Run stress recovery
analysis.vibration = true; % [FUTURE] Run free vibration / eigenvalue



%% 2. GENERATE JOB LIST (FLATTEN LOOPS)
% validate the input
assert(length(range_mesh1) == length(range_mesh2), ...
    'SETUP ERROR: range_mesh1 and range_mesh2 must have the exact same number of elements.');

% struct array 'jobs' where each entry is one analysis case.
fprintf('Generating job list...\n');
job = struct([]);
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
                        job(count).coef_fic    = coef;
                        job(count).normal_type = n_type{:};
                        job(count).elem_name   = elem_name;
                        job(count).num_dof     = num_dof;
                        job(count).h           = range_h(idx_h);
                        job(count).lamina_name = range_lamina{idx_lam};
                        job(count).nu          = range_nu{idx_lam};
                        job(count).kappa       = range_kappa{idx_lam};
                        job(count).h_list      = range_h_ratio{idx_lam} * range_h(idx_h);
                        job(count).C_list      = range_C_list{idx_lam};
                        job(count).tt_list     = range_tt_list{idx_lam};
                        job(count).num_mesh1   = range_mesh1(idx_mesh);
                        job(count).num_mesh2   = range_mesh2(idx_mesh);
                        job(count).run_static = analysis.static;
                        job(count).run_vib    = analysis.vibration;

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
total_time = tic;
useParallel = questdlg("Do you want to use paralel computing?", ... % The question
    'Confirm Action', ...                          % Dialog box title
    'Yes', 'No', 'No');
results_list = cell(total_steps, 1);
if strcmp(useParallel, 'Yes')
    if isempty(gcp('nocreate')), parpool; end
    parfor i = 1:total_steps
        results_list{i} = run_single_job(job(i), i, total_steps);
    end
else
    for i = 1:total_steps
        results_list{i} = run_single_job(job(i), i, total_steps);
    end
end

%% 4. POST-PROCESSING
fprintf('\n============================================================\n');
fprintf('RUNNING COMPLETE\n');
fprintf('Total Execution Time: %.2f seconds\n', toc(total_time));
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

function out = run_single_job(job, i, total_steps)
% 2. Setup Local FEM Structure (Isolated to this worker)
FEM = struct();
FEM.job_id = i;
FEM.coef_fic     = job.coef_fic;
FEM.normal_type  = job.normal_type;
FEM.package_name = job.elem_name;
FEM.elem_name    = job.elem_name;
FEM.h            = job.h;
FEM.num_mesh1    = job.num_mesh1;
FEM.num_mesh2    = job.num_mesh2;
FEM.lamina_name  = job.lamina_name;
FEM.nu           = job.nu;
FEM.kappa        = job.kappa;
FEM.h_list       = job.h_list;
FEM.C_list       = job.C_list;
FEM.tt_list      = job.tt_list;
FEM.num_dof      = job.num_dof;
FEM.run_static = job.run_static;
FEM.run_vib    = job.run_vib;

% 3. Run Analysis
loop_start = tic;
fprintf('\n--- [%02d/%d] Elem: %-8s | Mesh: %d x %d ---\n', i, total_steps, FEM.elem_name, FEM.num_mesh1, FEM.num_mesh2);
[res, geom, ~, prop, ~, log_content] = func_loop_wrapper(FEM);
loop_end = toc(loop_start);
fprintf('--- Job Completed in %.3f s ---\n', loop_end);
% Store results directly into a structure with descriptive field names
% These field names WILL become your table headers automatically.
out             = struct();
out.Element     = string(FEM.elem_name);
out.Normal_Type = string(FEM.normal_type);
out.Coef_Fic    = FEM.coef_fic;
out.Lamina      = FEM.lamina_name;
out.h           = prop.sec.h;
out.N_Mesh1     = FEM.num_mesh1;
out.N_Mesh2     = FEM.num_mesh2;
out.En          = geom.En;
out.En_part     = geom.En_c / geom.En; % m, b, s, mb
out.Result      = res.val;
out.Time_Assm   = res.time_assembly;
out.Time_Slv    = res.time_solver;
out.Time_Loop   = loop_end;
% Store the filename and the text content temporarily
out.Log_Filename = sprintf('stress_log_%03d_%s_mesh%d.txt', FEM.job_id, FEM.elem_name, FEM.num_mesh1);
out.Log_Content  = log_content;
end

%% 5. FUNCTIONS
function [res, geom, bc, prop, force, log] = func_loop_wrapper(FEM)
% STRUCTURE GEOMETRY AND BOUNDARY
% structure geometry
% FEM.package_name = 'DKMQ20';
% FEM.num_dof = 5;
% FEM.elem_name = '';
% FEM.coef_fic = 10^-3;
% FEM.normal_type = 'adapt';
FEM.R1  = 14;
FEM.R2  = 46;
FEM.b   = 20;
FEM.alp = 60 * (pi/180);
FEM.mass_type = 'lumped';
FEM.area_type = 'accurate';

% structure boundary
switch FEM.num_dof
    case 6
        FEM.fixity_code = ["UVWXYZ";"";"";""];
        
    case 5
        FEM.fixity_code = ["UVW12";"";"";""];
end
% generate a structure geometry
[FEM,geom,bc]=func_hook(FEM);


% MATERIAL CONSTITUTIVE
% material 1
prop.mat(1).label = 'isotrop';
prop.mat(1).E = 3.3e3;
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
% line load
force.nodal=[];
ID=func_IDloc(geom.node_map,'C');
xyz_start = geom.xyz(ID,:);
ID=func_IDloc(geom.node_map,'D');
xyz_end = geom.xyz(ID,:);
load_dof = zeros(1,FEM.num_dof);
load_dof(3)=1/FEM.b;
line_load = apply_nodal_line_load(geom.xyz, xyz_start, xyz_end, load_dof);
force.nodal =[force.nodal; line_load];

% body force
force.body=[zeros(1, FEM.num_dof)]; % body force on dof 1,2,3,..

% LOCAL AXES METHOD
% 1 = element side, option: 1 = side 1-2, 2 = side 1-4
% 2 = axis plane, option: 1 = XZ, 2 = YZ, 3 = XY
% 3 = global axis paralel, option: 1= X axis, 2 = Y axis, 3 = Z axis
FEM.t_method = 3;
FEM.t_option = 3;

% NORMAL VECTOR METHOD
angle_tolerance = 45; % for adapt type
geom = func_calc_normals(geom, angle_tolerance);

% RUN THE MODULE ANALYSIS
[glob, geom] = module_static_energy_new(FEM, geom, bc, prop, force);
[geom] = module_energy(FEM, geom, glob);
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
res.ID = geom.node_map(:,end);

% extract the displacement of the node ID
res.val(1,1:3) = mean(geom.U_nodal(res.ID, 1:3 ),1) * norm_coef;


% --- DISPLACEMENT LOGGING ---
toggle_log_disp = false;
    log.disp = "";
if toggle_log_disp
    % Build the Header
    log.disp = log.disp + sprintf('\n--- Displacements at Target Nodes ---\n');
    log.disp = log.disp + sprintf(' Node ID |      U      |      V      |      W      |    RotX     |    RotY     |    RotZ     |\n');
    log.disp = log.disp + sprintf('------------------------------------------------------------------------------------------------\n');
    
    num_target = length(res.ID);
    disp_nodes = zeros(num_target, 6); % Preallocate for up to 6 DOFs
    
    % Loop through each target node
    for i = 1:num_target
        n_id = res.ID(i);
        
        % Extract available DOFs (handles both 5 DOF and 6 DOF elements safely)
        dofs_available = size(geom.U_nodal, 2);
        cols_to_extract = min(6, dofs_available);
        disp_nodes(i, 1:cols_to_extract) = geom.U_nodal(n_id, 1:cols_to_extract) * norm_coef;
        
        % Print the nodal displacements (using %11.4e for scientific notation)
        log.disp = log.disp + sprintf('  %4d   | %11.4e | %11.4e | %11.4e | %11.4e | %11.4e | %11.4e |\n', ...
            n_id, disp_nodes(i,1), disp_nodes(i,2), disp_nodes(i,3), ...
            disp_nodes(i,4), disp_nodes(i,5), disp_nodes(i,6));
    end
    
    log.disp = log.disp + sprintf('------------------------------------------------------------------------------------------------\n');
    
    % Calculate and print the average
    disp_avg = mean(disp_nodes, 1);
    log.disp = log.disp + sprintf('  AVG    | %11.4e | %11.4e | %11.4e | %11.4e | %11.4e | %11.4e |\n', ...
        disp_avg(1), disp_avg(2), disp_avg(3), disp_avg(4), disp_avg(5), disp_avg(6));
    log.disp = log.disp + sprintf('------------------------------------------------------------------------------------------------\n\n');
end

toggle_log_stress = false;
    log.stress = "";
if toggle_log_stress
    num_node = length(res.ID);
    stress_node = zeros(num_node, 8);
    for i = 1:num_node
        current_node = res.ID(i);
        [elem_ids, local_idxs] = find(geom.conn == current_node);

        % Build the string instead of writing to disk
        log.stress = log.stress + sprintf('\n--- Stresses at Global Node %d ---\n', current_node);
        log.stress = log.stress + sprintf('Elem ID | Local Node |     Nxx     |     Nyy     |     Nxy     |     Mxx     |     Myy     |     Mxy     |\n');
        log.stress = log.stress + sprintf('----------------------------------------------------------------------------------------------------------\n');

        num_conn = length(elem_ids);
        stress_elem = zeros(num_conn, 8);
        for k = 1:num_conn
            e_id = elem_ids(k);
            loc_idx = local_idxs(k);
            stress_elem(k,:) = post.stress_elem{e_id}(loc_idx, :);

            log.stress = log.stress + sprintf('  %4d  |      %d     | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f |\n', ...
                e_id, loc_idx, ...
                stress_elem(k,1), stress_elem(k,2), stress_elem(k,3), ...
                stress_elem(k,4), stress_elem(k,5), stress_elem(k,6));
        end

        stress_node(i,:) = post.stress_nodal(current_node,:);
        log.stress = log.stress + sprintf('----------------------------------------------------------------------------------------------------------\n');
        log.stress = log.stress + sprintf('  AVG   |      -     | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f |\n', ...
            stress_node(i,1), stress_node(i,2), stress_node(i,3), ...
            stress_node(i,4), stress_node(i,5), stress_node(i,6));
        log.stress = log.stress + sprintf('----------------------------------------------------------------------------------------------------------\n');
    end
    log.stress = log.stress + newline;
end

% time record
res.time_assembly = geom.time_assembly;
res.time_solver = geom.time_solver;

% run('trialplot_single.m')

end

