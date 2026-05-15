
function [res_vib, geom, glob] = module_vibration(FEM, geom, bc, prop)

% Performs:
% 1. Dynamic Element Loading (K and M matrices)
% 2. Global Stiffness (K) & Mass (M) Assembly (Sparse Triplet Method)
% 3. Boundary Condition Partitioning (Fixed supports only)
% 4. Eigenvalue Solver (eigs) for Natural Frequencies & Mode Shapes

%======================================================================
% 1. UNPACK INPUTS
%======================================================================
elem_name = FEM.elem_name;
num_dof     = FEM.num_dof;
prop_const = prop.constitutive;
prop_ID = prop.assignID;

misc.coef_fic = FEM.coef_fic;
misc.t_method = FEM.t_method;
misc.t_option = FEM.t_option;
misc.num_dof = FEM.num_dof;
misc.mass_type = FEM.mass_type;
misc.area_type = FEM.area_type;

xyz   = geom.xyz;
conn  = geom.conn;
presc  = bc.presc;
fixity = bc.fixity;

normal_type = lower(FEM.normal_type);
switch normal_type
        case 'avg',   normal_all = geom.normal_avg;
        case 'ele',   normal_all = geom.normal_ele;
        case 'ril',   normal_all = geom.normal_ril;
        case 'adapt', normal_all = geom.normal_adapt;
end

% Number of modes to extract (default to 10 if not specified)
if isfield(FEM, 'num_modes')
    num_modes = FEM.num_modes;
else
    num_modes = 10;
end

% System Sizes
n_node          = size(xyz, 1);
n_elem          = size(conn, 1);
n_node_per_elem = size(conn, 2);
n_sys           = n_node * num_dof;

%======================================================================
% 2. DYNAMIC FUNCTION HANDLES
%======================================================================
prefix = '';
if isfield(FEM, 'package_name') && ~isempty(FEM.package_name)
    prefix = [FEM.package_name, '.'];
    elem_name = '';
end

name_K = [prefix, 'el_', elem_name, '_K'];
name_M = [prefix, 'el_', elem_name, '_M']; % <--- NEW: Mass Function

try
    handle_K = str2func(name_K);
    handle_M = str2func(name_M);
catch
    error(['Element function not found: %s or %s. \n' ...
        'Check your folder path or +package name.'], name_K, name_M);
end

% Determine how many outputs
num_Ke_cache = nargout(handle_K);
num_Me_cache = nargout(handle_M);


%======================================================================
% 3. ASSEMBLY (Sparse Triplet for K and M)
%======================================================================
fprintf('Starting K and M assembly for %d elements...\n', n_elem);
t_assembly_start = tic; 

n_k_elem = (n_node_per_elem * num_dof)^2;
sz       =  n_elem * n_k_elem;

% Triplets for K
K_row = zeros(sz, 1);
K_col = zeros(sz, 1);
K_val = zeros(sz, 1);

% Triplets for M
M_row = zeros(sz, 1);
M_col = zeros(sz, 1);
M_val = zeros(sz, 1);

ids_insert = 0;

Ke_cache = cell(n_elem, num_Ke_cache);
Me_cache = cell(n_elem, num_Me_cache);

for idx = 1:n_elem
        % Extract Element Data
        ni = conn(idx,:);
        xyz_elem   = xyz(ni,:);
        normal_elem = squeeze(normal_all(idx, :, :));
        prop_const_elem = prop_const(prop_ID(idx));

            % Global DOF Indices
    index = (ni-1)*num_dof + (1:num_dof).';
    index = index(:);

    % Element Stiffness
    Ke_temp = cell(1, num_Ke_cache);     % Create a temporary cell array to hold however many outputs the element gives
    [Ke_temp{:}] = handle_K(xyz_elem, prop_const_elem, normal_elem, misc);
    
    % 'Ke' is the first output, the others is energy
    Ke = Ke_temp{1};
    Ke_cache(idx, :) = Ke_temp;

    % Element Mass
    Me_temp = cell(1, nargout(handle_M));
    [Me_temp{:}] = handle_M(xyz_elem, prop_const_elem, misc);
    
    % 'Me' is the first output
    Me = Me_temp{1};

    % Store in Sparse Triplets
    [idcol, idrow] = meshgrid(index, index);
    range = ids_insert + (1:numel(Ke));
    
    K_row(range) = idrow(:);
    K_col(range) = idcol(:);
    K_val(range) = Ke(:);
    
    M_row(range) = idrow(:);
    M_col(range) = idcol(:);
    M_val(range) = Me(:);
    
    ids_insert = ids_insert + numel(Ke);
end

% Build Sparse Matrices
K_glob = sparse(K_row(1:ids_insert), K_col(1:ids_insert), K_val(1:ids_insert), n_sys, n_sys);
M_glob = sparse(M_row(1:ids_insert), M_col(1:ids_insert), M_val(1:ids_insert), n_sys, n_sys);

% Enforce exact symmetry to help the eigenvalue solver
K_glob = (K_glob + K_glob') / 2;
M_glob = (M_glob + M_glob') / 2;

time_assembly = toc(t_assembly_start); 
fprintf('Assembly completed in %.3f seconds.\n', time_assembly);

%======================================================================
% 4. BOUNDARY CONDITIONS (Partitioning Method)
%======================================================================
fix_dof = [];
% Process Fixity Flags (bc.fixity)
if ~isempty(fixity)
    fix_flags = fixity(:, 2:end);
    ni_list   = fixity(:, 1);
    [row, col]  = find(fix_flags == 1);
    fix_nodes   = ni_list(row);
    fix_dof_add = (fix_nodes - 1) * num_dof + col;
    fix_dof = [fix_dof; fix_dof_add];
end

if ~isempty(fix_dof)
    fix_dof = unique(fix_dof);
end

% Define Free DOFs
all_dof  = (1:n_sys)';
free_dof = setdiff(all_dof, fix_dof);

%======================================================================
% 5. EIGENVALUE SOLVER
%======================================================================
K_free = K_glob(free_dof, free_dof);
M_free = M_glob(free_dof, free_dof);

t_solver_start = tic; 
fprintf('Solving for lowest %d natural frequencies...\n', num_modes);

% eigs solves (K - lambda*M)*Phi = 0 for the smallest magnitude ('sm') eigenvalues
% Phi_free contains mode shapes, Lambda_mat contains omega^2
try
    [Phi_free, Lambda_mat] = eigs(K_free, M_free, num_modes, 'sm');
catch ME
    warning('Eigenvalue solver failed. Check for rigid body motions or unconstrained DOFs.');
    rethrow(ME);
end

time_solver = toc(t_solver_start); 
fprintf('Solving completed in %.3f seconds.\n', time_solver);

% Process Eigenvalues (Lambda = omega^2)
eigenvalues = diag(Lambda_mat);

% Sort modes from lowest to highest frequency (eigs doesn't always guarantee order)
[eigenvalues, sort_idx] = sort(eigenvalues);
Phi_free = Phi_free(:, sort_idx);

% Calculate Frequencies
omega   = sqrt(eigenvalues);       % Circular frequency (rad/s)
freq_Hz = omega / (2 * pi);        % Natural frequency (Hz)

%======================================================================
% 6. RECONSTRUCT GLOBAL MODE SHAPES
%======================================================================
% Re-insert the zero displacements at the fixed boundaries
Phi_glob = zeros(n_sys, num_modes);
Phi_glob(free_dof, :) = Phi_free;

%======================================================================
% 7. FORMAT OUTPUTS
%======================================================================
res_vib.frequencies_Hz = freq_Hz;
res_vib.omega_rad_s    = omega;
res_vib.eigenvalues    = eigenvalues;

% Reshape mode shapes for easy plotting: [Node x DOF x Mode]
Phi_nodal = zeros(n_node, num_dof, num_modes);
for m = 1:num_modes
    Phi_nodal(:, :, m) = reshape(Phi_glob(:, m), num_dof, []).';
end
res_vib.Phi_nodal = Phi_nodal;

geom.time_assembly = time_assembly;
geom.time_solver   = time_solver;

glob.K_glob   = K_glob;
glob.M_glob   = M_glob;
glob.Phi_glob = Phi_glob;

% Print Results to Command Window
fprintf('\n--- MODAL ANALYSIS RESULTS ---\n');
fprintf(' Mode | Frequency (Hz) | Omega (rad/s) \n');
fprintf('--------------------------------------\n');
for m = 1:num_modes
    fprintf('  %2d  |  %11.4f   |  %11.4f \n', m, freq_Hz(m), omega(m));
end
fprintf('--------------------------------------\n\n');

end
