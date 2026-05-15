function [glob, geom] = module_static_energy_new2(FEM, geom, bc, mat, force)
% MODULECORE1_R6 Core Linear Static Solver (Professional Edition)
%--------------------------------------------------------------------------
% Performs:
% 1. Dynamic Element Loading (Supports Packages)
% 2. Global Stiffness (K) & Force (F) Assembly (Sparse Triplet Method)
% 3. External Load Application (Nodal & Body)
% 4. Boundary Condition Partitioning
% 5. Linear Solver (U = K\F) & Reaction Calculation
%--------------------------------------------------------------------------

%======================================================================
% 1. UNPACK INPUTS
%======================================================================
% Analysis type check
is_static = true;
if isfield(FEM, 'analysis') && strcmpi(FEM.analysis, 'MODAL')
    is_static = false;
end

% FEM Parameters
elem_name = FEM.elem_name;
n_dof     = FEM.num_dof;
coef_fic  = FEM.coef_fic;

% Geometry
xyz   = geom.xyz;
normal_type = lower(FEM.normal_type);
switch normal_type
        case 'avg'
            normal_all = geom.normal_avg;
        case 'ele'
            normal_all = geom.normal_ele;
        case 'ril'
            normal_all = geom.normal_ril;
        case 'adapt'
            normal_all = geom.normal_adapt;
end
conn  = geom.conn;
t_ref = geom.t_ref;

% Boundary Conditions
presc  = bc.presc;
fixity = bc.fixity;

% Safely Unpack Force Vectors
f_body  = [];
if isfield(force, 'body') && ~isempty(force.body)
    f_body = force.body;
end

f_nodal = [];
if isfield(force, 'nodal') && ~isempty(force.nodal)
    f_nodal = force.nodal;
end

% System Sizes
n_node          = size(xyz, 1);
n_elem          = size(conn, 1);
n_node_per_elem = size(conn, 2);
n_sys           = n_node * n_dof;

%======================================================================
% 2. DYNAMIC FUNCTION HANDLES
%======================================================================
prefix = '';
if isfield(FEM, 'package_name') && ~isempty(FEM.package_name)
    prefix = [FEM.package_name, '.'];
    elem_name = '';
end

name_K = [prefix, 'el_', elem_name, '_K'];
name_F = [prefix, 'el_', elem_name, '_F'];
try
    handle_K = str2func(name_K);
    if is_static
        handle_F = str2func(name_F);
    end
catch
    error(['Element function not found: %s or %s. \n' ...
        'Check your folder path or +package name.'], name_K, name_F);
end

% Determine how many outputs this specific element formulation provides
num_out = nargout(handle_K);



%======================================================================
% 3. ASSEMBLY (Sparse Triplet)
%======================================================================
t_assembly_start = tic; % <--- [START TIMER 1]
n_k_elem = (n_node_per_elem * n_dof)^2;
sz       =  n_elem * n_k_elem;
K_row = zeros(sz, 1);
K_col = zeros(sz, 1);
K_val = zeros(sz, 1);
ids_insert = 0;
F_glob = zeros(n_sys, 1);
Ke_recap = cell(n_elem, num_out);

for idx = 1:n_elem
    % Extract Element Data
    ni = conn(idx,:);
    xyz_elem   = xyz(ni,:);
    normal_elem = squeeze(normal_all(idx, :, :));

    % Global DOF Indices
    index = (ni-1)*n_dof + (1:n_dof).';
    index = index(:);

    % 2. FETCH THE MATERIAL FOR THIS SPECIFIC ELEMENT
    mat_id = elem_mat_id(idx);          % Look up the ID (e.g., 1 or 2)
    mat_elem = mat_lib(mat_id);      % Grab that struct from the library
    
    % Element Stiffness
    out_temp = cell(1, num_out);     % Create a temporary cell array to hold however many outputs the element gives
    [out_temp{:}] = handle_K(xyz_elem, mat_elem, normal_elem, t_ref, coef_fic);
    
    % Ke is ALWAYS the first output. Extract it for the global assembly.
    Ke = out_temp{1};
    
    % Cache the entire set of outputs for the Energy Loop
    Ke_recap(idx, :) = out_temp;

    
    % Store in Sparse Triplets
    [idcol, idrow] = meshgrid(index, index);
    range = ids_insert + (1:numel(Ke));
    K_row(range) = idrow(:);
    K_col(range) = idcol(:);
    K_val(range) = Ke(:);
    ids_insert = ids_insert + numel(Ke);
    
    % Element Force (F) - Body
    if is_static && ~isempty(f_body) 
        Fe = handle_F(xyz_elem, f_body, n_node);
        F_glob(index) = F_glob(index) + Fe;
    end
end

% Build Sparse Matrix
K_glob = sparse(K_row(1:ids_insert), K_col(1:ids_insert), K_val(1:ids_insert), n_sys, n_sys);
time_assembly = toc(t_assembly_start); % <--- [STOP TIMER 1]

%======================================================================
% 4. APPLY EXTERNAL LOADS
%======================================================================
if is_static
    % Nodal Forces
    if ~isempty(f_nodal)
        for idx = 1:size(f_nodal, 1)
            ni   = f_nodal(idx, 1);
            vals = f_nodal(idx, 2:end).';
            index = (ni-1)*n_dof + (1:n_dof).';
            F_glob(index) = F_glob(index) + vals;
        end
    end
end

% CRITICAL: Save original external force for Reaction Calculation
F_ext = F_glob;

%======================================================================
% 5. BOUNDARY CONDITIONS (Partitioning Method)
%======================================================================
U_glob  = zeros(n_sys, 1);
fix_dof = [];

% Process Fixity Flags (bc.fixity)
if ~isempty(fixity)
    fix_flags = fixity(:, 2:end);
    ni_list   = fixity(:, 1);
    [row, col]  = find(fix_flags == 1);
    fix_nodes   = ni_list(row);
    fix_dof_add = (fix_nodes - 1) * n_dof + col;
    fix_dof = [fix_dof; fix_dof_add];
end

% Process Prescribed Displacements (bc.presc)
if ~isempty(presc)
    ni   = presc(:, 1);
    dof  = presc(:, 2);
    vals = presc(:, 3);
    presc_dof = (ni - 1) * n_dof + dof;
    U_glob(presc_dof) = vals;
    fix_dof = [fix_dof; presc_dof];
end

% Consolidate Indices
if ~isempty(fix_dof)
    % Remove duplicates and sort
    fix_dof = unique(fix_dof);
    % Adjust Force Vector for non-zero prescribed displacements
    F_glob = F_glob - K_glob * U_glob;
end

% Define Free DOFs
all_dof  = (1:n_sys)';
free_dof = setdiff(all_dof, fix_dof);

%======================================================================
% 6. SOLVER & REACTIONS
%======================================================================
R_glob = zeros(n_sys, 1);

if is_static
    K_free = K_glob(free_dof, free_dof);
    F_free = F_glob(free_dof);
    
    t_solver_start = tic; % <--- [START TIMER 2]
    
    % Solve
    U_free = K_free \ F_free;
    
    time_solver = toc(t_solver_start); % <--- [STOP TIMER 2]
    
    % Reconstruct Global Displacement
    U_glob(free_dof) = U_free;
    
    % Calculate Reactions (Using stored F_ext)
    if ~isempty(fix_dof)
        R_glob(fix_dof) = K_glob(fix_dof,:) * U_glob - F_ext(fix_dof);
    end
else
    % Modal Analysis: Return K and F=0
end

% Check number of outputs defined in the element function
num_out = nargout(handle_K);

En    = zeros(1);
En_m  = zeros(1);
En_b  = zeros(1);
En_s  = zeros(1);
En_mb = zeros(1);
En_u  = zeros(1);
En_dlt = zeros(1);
En_u_dlt = zeros(1);
En_b_u  = zeros(1);
En_b_dlt  = zeros(1);
En_s_u  = zeros(1);
En_s_dlt  = zeros(1);
En_mb_u  = zeros(1);
En_mb_dlt  = zeros(1);
En_b_u_dlt  = zeros(1);
En_s_u_dlt  = zeros(1);
En_mb_u_dlt  = zeros(1);

for idx = 1:n_elem
    % Extract Element Data
    ni = conn(idx,:);
    xyz_elem   = xyz(ni,:);
    switch normal_type
        case 'avg'
            normal_elem = squeeze(geom.normal_avg(idx, :, :));
        case 'ele'
            normal_elem = squeeze(geom.normal_ele(idx, :, :));
        case 'ril'
            normal_elem = squeeze(geom.normal_ril(idx, :, :));
        case 'adapt'
            normal_elem = squeeze(geom.normal_adapt(idx, :, :));
    end
    
    % Global DOF Indices
    index = (ni-1)*n_dof + (1:n_dof).';
    index = index(:);
    
    u_e = U_glob(index);
    
    if num_out == 1
        Ke = Ke_recap{idx, 1};
        En    = En + 0.5 * u_e.' * Ke   * u_e;
    elseif num_out == 5
        Ke = Ke_recap{idx, 1};
        Km = Ke_recap{idx, 2};
        Kb = Ke_recap{idx, 3};
        Ks = Ke_recap{idx, 4};
        Kmb = Ke_recap{idx, 5};

        En    = En + 0.5 * u_e.' * Ke   * u_e;
        En_m  = En_m   + 0.5 * u_e.' * Km   * u_e;
        En_b  = En_b   + 0.5 * u_e.' * Kb   * u_e;
        En_s  = En_s   + 0.5 * u_e.' * Ks   * u_e;
        En_mb = En_mb  + 0.5 * u_e.' * Kmb  * u_e;
    elseif num_out == 17
        [Ke, Km, Kb, Ks, Kmb,...
            K_u, K_dlt, K_u_dlt,...
            Kb_u, Kb_dlt, Ks_u, Ks_dlt, Kmb_u, Kmb_dlt, ...
            Kb_u_dlt, Ks_u_dlt, Kmb_u_dlt] = handle_K(xyz_elem, mat, normal_elem, t_ref, coef_fic);
        
        En    = En + 0.5 * u_e.' * Ke   * u_e;
        En_m  = En_m   + 0.5 * u_e.' * Km   * u_e;
        En_b  = En_b   + 0.5 * u_e.' * Kb   * u_e;
        En_s  = En_s   + 0.5 * u_e.' * Ks   * u_e;
        En_mb = En_mb  + 0.5 * u_e.' * Kmb  * u_e;
        
        dlt_bt_e = - K_dlt \ K_u_dlt.' * u_e;
        En_u      = En_u + 0.5 * u_e.' * K_u   * u_e;
        En_dlt    = En_dlt + 0.5 * dlt_bt_e.' * K_dlt * dlt_bt_e;
        En_u_dlt  = En_u_dlt + 0.5 * u_e.' * K_u_dlt * dlt_bt_e;
        En_b_u  = En_b_u + 0.5 * u_e.' * Kb_u * u_e;
        En_b_dlt  = En_b_dlt + 0.5 * dlt_bt_e.' * Kb_dlt * dlt_bt_e;
        En_s_u  = En_s_u + 0.5 * u_e.' * Ks_u * u_e;
        En_s_dlt  = En_s_dlt + 0.5 * dlt_bt_e.' * Ks_dlt * dlt_bt_e;
        En_mb_u  = En_mb_u + 0.5 * u_e.' * Kmb_u * u_e;
        En_mb_dlt  = En_mb_dlt + 0.5 * dlt_bt_e.' * Kmb_dlt * dlt_bt_e;
        En_b_u_dlt  = En_b_u_dlt + 0.5 * u_e.' * Kb_u_dlt * dlt_bt_e;
        En_s_u_dlt  = En_s_u_dlt + 0.5 * u_e.' * Ks_u_dlt * dlt_bt_e;
        En_mb_u_dlt  = En_mb_u_dlt + 0.5 * u_e.' * Kmb_u_dlt * dlt_bt_e;
    end
end

%======================================================================
% 7. FORMAT OUTPUTS
%======================================================================
geom.U_nodal = reshape(U_glob, n_dof, []).';
geom.F_nodal = reshape(F_glob, n_dof, []).';
geom.R_nodal = reshape(R_glob, n_dof, []).';

% Save Detailed Energy
geom.En       = zeros(1);           % Total
geom.En_c     = zeros(1,4);         % Coupling
geom.En_cs    = zeros(1,3);
geom.En_m     = zeros(1);
geom.En_b     = zeros(1,3);
geom.En_s     = zeros(1,3);
geom.En_mb    = zeros(1,3);

if num_out == 1
    geom.En     = En;        % Total
elseif num_out == 5
    geom.En     = En;        % Total
    geom.En_c   = [En_m, En_b, En_s, En_mb];         % Coupling
elseif num_out == 17
    geom.En     = En;        % Total
    geom.En_c   = [En_m, En_b, En_s, En_mb];         % Coupling
    geom.En_cs  = [En_u, En_dlt, En_u_dlt];
    geom.En_b   = [En_b_u, En_b_dlt, En_b_u_dlt];
    geom.En_s   = [En_s_u, En_s_dlt, En_s_u_dlt];
    geom.En_mb  = [En_mb_u, En_mb_dlt, En_mb_u_dlt];
end

geom.time_assembly = time_assembly;
geom.time_solver   = time_solver;

glob.K = K_glob;
glob.F = F_glob;
glob.U = U_glob;
glob.R = R_glob;

end