% =========================================================================
% MAIN SCRIPT: PARAMETRIC STUDY OF SHELL ELEMENTS
% =========================================================================
% DESCRIPTION:
%   This script performs a parametric sweep analysis on finite element shell
%   structures. It iterates through defined ranges of coefficients, element
%   types, and mesh densities.
%
% OUTPUT:
%   - Terminal progress updates.
%   - A recap table summarizing input parameters, results, and execution time.
% =========================================================================

%% 1. INITIALIZATION
% -------------------------------------------------------------------------
% Clear workspace, command window, and close figures
clear; clc; close all;
format short;

% Initialize performance profiling tools
profile off; profile on;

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

%% 2. PARAMETRIC LOOP CONFIGURATION
% -------------------------------------------------------------------------
% Start global timer for the entire study
total_timer = tic;
loop = 0;

% Set Base Finite Element Parameters
% Define Parameter Ranges (Sweep Variables)
range_coef_fic  = [1e-6];         % Fictitious coefficient values
range_normal_type = {'ril', 'ele'};
range_elem_name = {
    'DKMQ20_ORTHO', 'DKMQ24_ORTHO'
    'MITC20', 'MITC24'
        'BKWH20', 'BKWH24'

    % 'BKWH24', 'DKMQ24', 'DKQ24', 'MITC24'
    % 'DKQ24', 'DKMQ24', 'BKWH24', 'MITC24'
    % 'BKWH24_FIC0', 'BKWH24_FIC1'
    % 'DKMQ24_FIC0', 'DKMQ24_FIC1'
    % 'DKQ24_FIC0' , 'DKQ24_FIC1'
    % 'MITC24_FIC0', 'MITC24_FIC1'
    };
range_num_dof = [
    5, 6
    5, 6
    5, 6
    ]; % must coherent with each element namerange_h          = 1./[100 1000 10000 100000];

range_h          = [0.1 0.1 0.1];
range_radius     = [5 10 100];

range_mesh1      = [4 8 12 16 24 32 36 48 64];   % Mesh division densities
range_mesh2      = [4 8 12 16 24 32 36 48 64];   % Mesh division densities
range_mesh1      = [32];   % Mesh division densities
range_mesh2      = [32];   % Mesh division densities

% range_mesh1      = [4 8];   % Mesh division densities
% range_mesh2      = [4 8];   % Mesh division densities


range_lamina = {'2-layer', '10-layer'};
range_kappa = {[5/6, 0; 0, 5/6], [5/6, 0; 0, 5/6]};

% range_kappa = {[0.5829, 0; 0, 0.8027], [0.684, 0; 0, 0.6023]}; % modify
range_h_list = {[1/2, 1/2], [1/10, 1/10, 1/10, 1/10, 1/10, 1/10, 1/10, 1/10, 1/10, 1/10]};
range_C_list = {[1, 1], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]}; % C weaker factor
range_tt_list = {[0, 90], [0, 90, 0, 90, 0, 90, 0, 90, 0, 90]};


% Calculate Total Iterations for Progress Tracking
total_steps = ...
    numel(range_coef_fic) * ...
    numel(range_normal_type) * ...
    numel(range_elem_name) * ...
    numel(range_h) * ...
    numel(range_lamina) * ...
    numel(range_mesh1);

% Display Start Banner
fprintf('\n============================================================\n');
fprintf('STARTING PARAMETRIC STUDY (%d Total Cases)\n', total_steps);
fprintf('==============================================================\n');

% Pre-allocate cell array for results to optimize memory usage
% Columns: [Element, Coef_Fic, Mesh, Nu, Kappa, Result, Time]
recap_data = cell(total_steps, 11);

%% 3. EXECUTION LOOP
% -------------------------------------------------------------------------
for coef_fic = range_coef_fic
    for normal_type_temp = range_normal_type
        normal_type = normal_type_temp{:};
        for idx_elem = 1:numel(range_elem_name)
            elem_name_temp = range_elem_name(idx_elem);
            elem_name = elem_name_temp{:}; % Extract string from cell
            num_dof   = range_num_dof(idx_elem);            
            for idx_h = 1:length(range_h)
                for idx_lamina = 1:length(range_lamina)
                    for idx_mesh = 1:length(range_mesh1)
                        % -------------------------------------------------------------
                        % Iteration Setup
                        % -------------------------------------------------------------
                        loop = loop + 1;
                        loop_tic = tic; % Start timer for specific iteration
                        % Print Start Status, Format: [Step/Total] ElementName |
                        fprintf('[%02d/%d] %-8s |... ', loop, total_steps, elem_name);
                        % Update FEM Structure with Current Parameters
                        FEM.coef_fic     = coef_fic;
                        FEM.normal_type  = normal_type;
                        FEM.package_name = elem_name;
                        FEM.elem_name    = elem_name;
                        FEM.num_dof      = num_dof;
                        FEM.h            = range_h(idx_h);
                        FEM.R            = range_radius(idx_h);
                        FEM.num_mesh1    = range_mesh1(idx_mesh);
                        FEM.num_mesh2    = range_mesh2(idx_mesh);
                        FEM.lamina_name  = range_lamina{idx_lamina};
                        FEM.kappa        = range_kappa{idx_lamina};
                        FEM.h_list       = range_h_list{idx_lamina};
                        FEM.C_list       = range_C_list{idx_lamina};
                        FEM.tt_list      = range_tt_list{idx_lamina};

                        % -------------------------------------------------------------
                        % Run Analysis
                        % -------------------------------------------------------------
                        % Call wrapper to handle geometry, material, and solver
                        [res, geom, bc, mat, force] = func_loop_wrapper(FEM);

                        % -------------------------------------------------------------
                        % Data Storage & Status Update
                        % -------------------------------------------------------------
                        loop_time = toc(loop_tic); % Calculate iteration duration

                        % Print Success Status
                        fprintf('Done (%.3fs)\n', loop_time);

                        % Store results in recap cell array
                        recap_data(loop, :) = { ...
                            string(FEM.elem_name), ... % Element Type
                            string(FEM.normal_type), ... % normal type
                            FEM.coef_fic,          ... % Fictitious Coeff
                            FEM.lamina_name,            ...
                            mat.h, ...
                            FEM.R, ...
                            FEM.num_mesh1,           ... % Mesh Density
                            geom.En,               ...
                            res.val(3),               ... % Displacement Result
                            res.time_assembly,      ...
                            res.time_solver         ...
                            };
                    end
                end
            end
        end
    end
end

%% 4. POST-PROCESSING & DISPLAY
% -------------------------------------------------------------------------
% Define Column Headers for the Summary Table
header_names = [...
    "Element",...
    "Normal_type", ...
    "Coef_Fic", ...
    'mat',...
    'h', ....
    'R', ....
    "N_Mesh1", ...
    'Energy', ...
    "Result",...
    "Time1",...
    "Time2"];

% Convert Cell Array to MATLAB Table for better visualization
recap_table = cell2table(recap_data, "VariableNames", header_names);
recap_table = splitvars(recap_table);


% Display Final Summary and Global Timing
fprintf('\n============================================================\n');
fprintf('STUDY COMPLETE\n');
fprintf('Total Execution Time: %.2f seconds\n', toc(total_timer));
fprintf('============================================================\n');

% Output the Result Table to Command Window
disp(recap_table);
timestamp = string(datetime('now', 'Format', 'yyyy-MM-dd_HH-mm'));
filename = "recap_table_" + timestamp + ".mat";

% Check user response and file existence before running initialization
resp = strtrim(lower(input("Do you want to save the result? [Y/N]: ", 's')));
if any(strcmp(resp, {'y', 'yes'}))
    save(filename, 'recap_table');
    fprintf('result is saved');
else
    fprintf('result is not saved');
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

% OPT-1
switch FEM.num_dof
    case 6
FEM.fixity_code = ["W";"UYZ";"VXZ";"W"]; % 1/4 model
FEM.corner_fixity_code = ["W";"UWYZ";"UVXYZ";"VWXZ"]; 
    case 5
FEM.fixity_code = ["W";"U2";"V2";"W"]; % 1/4 model
FEM.corner_fixity_code = ["W";"UW2";"UV12";"VW2"]; 
end



% OPT-2
switch FEM.num_dof
    case 6
FEM.fixity_code = ["W";"W";"W";"W"]; % 1/4 model
FEM.corner_fixity_code = ["UVW";"W";"W";"W"]; 
    case 5
FEM.fixity_code = ["W";"W";"W";"W"]; % 1/4 model
FEM.corner_fixity_code = ["UVW";"W";"W";"W"]; 
end

FEM.L = 1;
FEM.t_ref = [1 0 0];
[geom,bc,res]=func_shell_square_spherical_4n_full(FEM); % function [nodeID,node,EL,RS]=func_platsq_4n(Lx,Ly,Nx,Ny,RStype,ndof,theta)
geom.L = FEM.L;

% 6. MATERIAL
mat.E_L_ref = 25;
mat.E_T_ref = 1;
mat.nu_LT_ref = 0.25;
mat.nu_TZ_ref = 0.25;
mat.h_list = FEM.h_list * FEM.h;
mat.G_LT_ref = 0.5;
mat.G_LZ_ref = 0.5; % still assumption
mat.G_TZ_ref = 0.2;


mat.kappa = FEM.kappa;
mat.tt_list = FEM.tt_list;
mat.C_list = FEM.C_list;
mat = func_mat_sandwich_ortho(mat);

% 6. FORCES (force)
%----------------------------------------------------------------------
ID = func_IDloc(geom.node_map,'mid');
force.nodal=[ID zeros(1, FEM.num_dof)];
force.nodal(1,1+3)=-0.25;
force.nodal(1,1+3)=-1;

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

norm_coef = 100 * mat.E_T_ref * mat.h^3 / FEM.L^4;

% 6. Extract Specific Nodal Result (based on res.ID)
ID = func_IDloc(geom.node_map,'mid');
res.val = geom.U_nodal(ID, 3) * norm_coef;

res.time_assembly = geom.time_assembly;
res.time_solver = geom.time_solver;


end