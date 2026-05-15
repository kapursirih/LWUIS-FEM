% -------------------------------------------------------------------------
% Core Environment Setup
% -------------------------------------------------------------------------
% Prompt user to load external core libraries/paths if necessary
resp = strtrim(lower(input("Do you want to initiate core program? [Y/N]: ", 's')));

% Check user response and file existence before running initialization
if any(strcmp(resp, {'y', 'yes'}))
    if exist('CORE/init.m', 'file')
        run('CORE/init.m');
    else
        warning('CORE/init.m not found. Proceeding without initialization.');
    end
end

% =========================================================================
% MAIN SCRIPT: PARAMETRIC STUDY OF SHELL ELEMENTS (PARALLEL VERSION)
% =========================================================================
clear; clc; close all;
format short;

%% 1. PARAMETER DEFINITIONS
useParallel = 1; % default setting = 0
range_coef_fic    = 1e-6;
range_normal_type = {'ele', 'avg' , 'ril'};
range_elem       = {
    'DKMQ24_ORTHO', 6
    'BKWH24', 6
    'MITC24', 6
    'BKWH20', 5
    'MITC20', 5
    'DKMQ20_ORTHO', 5
    };
range_h          = 0.01;
range_radius     = [inf 5 10 20 50 100 ];
range_lamina      = {'2-layer', '2-layer-rot', '3-layer', '4-layer'};
range_mesh1      = [2 4 8 12 16 24 32 36 48 64 128];   % Mesh division densities




% Dependent arrays (linked to range_lamina index)
range_kappa = {[5/6, 0; 0, 5/6], ...
    [5/6, 0; 0, 5/6], ...
    [5/6, 0; 0, 5/6], ...
    [5/6, 0; 0, 5/6]};
range_h_ratio = {[1/2, 1/2], ...
    [1/2, 1/2], ...
    [1/3, 1/3, 1/3], ...
    [1/4, 1/4, 1/4, 1/4]};
range_C_list = {[1, 1], ...
    [1, 1], ...
    [1, 1, 1], ...
    [1, 1, 1, 1]}; % C weaker factor
range_tt_list = {[0, 90], ...
    [90, 0], ...
    [0, 90, 0], ....
    [0, 90, 90, 0]};

%% 2. GENERATE JOB LIST (FLATTEN LOOPS)
% We create a struct array 'jobs' where each entry is one analysis case.
fprintf('Generating job list...\n');
jobs = struct([]);
count = 0;
for coef = range_coef_fic
    for n_type = range_normal_type
        for idx_elem = 1:size(range_elem,1)
            elem_name = range_elem{idx_elem,1};
            num_dof   = range_elem{idx_elem,2};
            for idx_h = 1:length(range_h)
                for idx_rad = 1:length(range_radius)
                    for idx_lam = 1:length(range_lamina)
                        for idx_mesh = 1:length(range_mesh1)
                            count = count + 1;

                            % Store parameters for this specific run
                            jobs(count).coef_fic    = coef;
                            jobs(count).normal_type = n_type{:};
                            jobs(count).elem_name   = elem_name;
                            jobs(count).num_dof     = num_dof;
                            jobs(count).h           = range_h(idx_h);
                            jobs(count).R          = range_radius(idx_rad);
                            jobs(count).lamina_name = range_lamina{idx_lam};
                            jobs(count).kappa       = range_kappa{idx_lam};
                            jobs(count).h_list      = range_h_ratio{idx_lam} * range_h(idx_h);
                            jobs(count).C_list      = range_C_list{idx_lam};
                            jobs(count).tt_list     = range_tt_list{idx_lam};
                            jobs(count).num_mesh1   = range_mesh1(idx_mesh);
                            jobs(count).num_mesh2   = range_mesh1(idx_mesh);
                        end
                    end
                end
            end
        end
    end
end

total_steps = count;
fprintf('Total Cases to Run: %d\n', total_steps);

%% 3. EXECUTION LOOP
% --- Parallel Pool Logic ---
if useParallel == 1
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
        FEM.R            = jobs(i).R;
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
        [res, geom, ~, mat, ~] = func_loop_wrapper(FEM);
        loop_time = toc(loop_tic);

        % Store results directly into a structure with descriptive field names
        % These field names WILL become your table headers automatically.
        out             = struct();
        out.Element     = string(FEM.elem_name);
        out.Normal_Type = string(FEM.normal_type);
        out.Coef_Fic    = FEM.coef_fic;
        out.Lamina      = FEM.lamina_name;
        out.h           = mat.h;
        out.R           = FEM.R;
        out.N_Mesh      = FEM.num_mesh1;
        out.Energy      = geom.En;
        out.Result      = res.val;
        out.Time_Assm   = res.time_assembly;
        out.Time_Slv    = res.time_solver;
        out.Time_Loop   = loop_time;

        % Sliced assignment
        results_list{i} = out;
    end
else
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
        FEM.R            = jobs(i).R;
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
        [res, geom, ~, mat, ~] = func_loop_wrapper(FEM);
        loop_time = toc(loop_tic);

        % Store results directly into a structure with descriptive field names
        % These field names WILL become your table headers automatically.
        out             = struct();
        out.Element     = string(FEM.elem_name);
        out.Normal_Type = string(FEM.normal_type);
        out.Coef_Fic    = FEM.coef_fic;
        out.Lamina      = FEM.lamina_name;
        out.h           = mat.h;
        out.R           = FEM.R;
        out.N_Mesh      = FEM.num_mesh1;
        out.Energy      = geom.En;
        out.Result      = res.val;
        out.Time_Assm   = res.time_assembly;
        out.Time_Slv    = res.time_solver;
        out.Time_Loop   = loop_time;

        % Sliced assignment
        results_list{i} = out;
    end
end


%% 4. POST-PROCESSING
recap_table = struct2table(cell2mat(results_list));
disp(recap_table);
timestamp = string(datetime('now', 'Format', 'yyyy-MM-dd_HH-mm'));
filename = "recap_table_" + timestamp + ".mat";

resp = strtrim(lower(input("Do you want to save the result? [Y/N]: ", 's')));
if any(strcmp(resp, {'y', 'yes'}))
    save(filename, 'recap_table');
    fprintf('Result saved to %s\n', filename);
end

%% 5. FUNCTIONS
% -------------------------------------------------------------------------
function [res, geom, bc, mat, force] = func_loop_wrapper(FEM)
% FUNC_LOOP_WRAPPER
% Purpose:
%   Orchestrates the individual analysis step. It handles mesh generation,
%   material property calculations, and the static solver call.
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

% 1. GEOMETRY AND BOUNDARY CONDITION
switch FEM.num_dof % OPT-1
    case 6
        FEM.fixity_code = ["WY";"UYZ";"VXZ";"WX"]; % 1/4 model
        FEM.corner_fixity_code = ["WXY";"UWYZ";"UVXYZ";"VWXZ"];
    case 5
        FEM.fixity_code = ["W2";"U2";"V1";"W1"]; % 1/4 model
        FEM.corner_fixity_code = ["W12";"UW2";"UV12";"VW1"];
end

% 1. GEOMETRY AND BOUNDARY CONDITION
switch FEM.num_dof % OPT-2
    case 6
        FEM.fixity_code = ["UVWY";"UYZ";"VXZ";"UVWX"]; % 1/4 model
        FEM.corner_fixity_code = ["UVWXY";"UVWYZ";"UVXYZ";"UVWXZ"];
    case 5
        FEM.fixity_code = ["UVW2";"U2";"V1";"UVW1"]; % 1/4 model
        FEM.corner_fixity_code = ["UVW12";"UVW2";"UV12";"UVW1"];
end

FEM.L = 1;
FEM.t_ref = [1 0 0];
[geom,bc,res]=func_shell_square_spherical_4n(FEM); % function [nodeID,node,EL,RS]=func_platsq_4n(Lx,Ly,Nx,Ny,RStype,ndof,theta)



% 6. MATERIAL

mat.E_L_ref = 25 *10^6;
mat.E_T_ref = 1 *10^6;
mat.nu_LT_ref = 0.25;
mat.nu_TZ_ref = 0.25;
mat.G_LT_ref = 0.5*10^6;
mat.G_LZ_ref = 0.5*10^6; % still assumption
mat.G_TZ_ref = 0.2*10^6;

mat.h_list = FEM.h_list;
mat.kappa = FEM.kappa;
mat.tt_list = FEM.tt_list;
mat.C_list = FEM.C_list;
mat = func_mat_sandwich_ortho(mat);

% 6. FORCES (force)
%----------------------------------------------------------------------
ID = func_IDloc(geom.node_map,'3');
force.nodal=[ID zeros(1, FEM.num_dof)];
force.nodal(1,1+3)=-0.25;
force.body=[zeros(1, FEM.num_dof)]; % body force on dof 1,2,3,..
force.edge=[1 2 zeros(1, FEM.num_dof)]; % distributed force on dof 1,2,3...

% calculate normal vector based on geometry
switch lower(FEM.normal_type)
    case 'ril'
        geom.normal = geom.normal_ril;
    case 'avg'
        geom.normal = geom.normal_avg;
    case 'ele'
        geom.normal = [];
end

% 4. Adjust Coefficient based on Bending Stiffness (D_ben)
FEM.coef_fic = FEM.coef_fic * mat.H_LL;

% 5. Run Static Solver Module
[~, geom] = module_static_energy(FEM, geom, bc, mat, force);

norm_coef = 100* mat.E_T_ref * mat.h^3 / FEM.L^2;

% 6. Extract Specific Nodal Result (based on res.ID)
res.val = geom.U_nodal(res.ID(3), 3) * norm_coef;

res.time_assembly = geom.time_assembly;
res.time_solver = geom.time_solver;


end