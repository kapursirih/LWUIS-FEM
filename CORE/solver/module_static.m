function [glob, geom] = module_static(FEM, geom, bc, mat, force)
% MODULECORE1_R6 Core Linear Static Solver (Professional Edition)
%--------------------------------------------------------------------------
% Performs:
% 1. Dynamic Element Loading (Supports Packages)
% 2. Global Stiffness (K) & Force (F) Assembly (Sparse Triplet Method)
% 3. External Load Application (Nodal & Edge)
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
normal = []; 
if strcmp(normal_type, 'avg') && isfield(geom, 'normal_avg')
    normal = geom.normal_avg;
elseif strcmp(normal_type, 'ril') && isfield(geom, 'normal_ril')
    normal = geom.normal_ril;
end

conn  = geom.conn;
t_ref = geom.t_ref;

% Boundary Conditions
presc  = bc.presc;
fixity = bc.fixity;

% Force Vectors
f_body  = force.body;
f_edge  = force.edge;
f_nodal = force.nodal;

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

for i = 1:n_elem
    % Extract Element Data
    ni = conn(i,:);
    xyz_elem   = xyz(ni,:);
    normal_elem = [];
    if ~isempty(normal)
        normal_elem = normal(ni,:);
    end

    % Global DOF Indices
    index = (ni-1)*n_dof + (1:n_dof).';
    index = index(:);

    % Element Stiffness
    Ke = handle_K(xyz_elem, mat, normal_elem, t_ref, coef_fic);

    % Store in Sparse Triplets
    [idcol, idrow] = meshgrid(index, index);

    range = ids_insert + (1:numel(Ke));
    K_row(range) = idrow(:);
    K_col(range) = idcol(:);
    K_val(range) = Ke(:);

    ids_insert = ids_insert + numel(Ke);

    % Element Force (F) - Body
    if is_static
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
        for i = 1:size(f_nodal, 1)
            ni   = f_nodal(i, 1);
            vals = f_nodal(i, 2:end).';

            index = (ni-1)*n_dof + (1:n_dof);
            F_glob(index) = F_glob(index) + vals;
        end
    end

    % Distributed Edge Forces
    if ~isempty(f_edge)
        for i = 1:size(f_edge, 1)
            n1 = f_edge(i, 1);
            n2 = f_edge(i, 2);
            q  = f_edge(i, 3:end).';

            % Length Calculation
            L = norm(xyz(n2,:) - xyz(n1,:));

            % Lumped Load Approach
            F_lump = (L * q) / 2;

            index1 = (n1-1) * n_dof + (1:n_dof);
            index2 = (n2-1) * n_dof + (1:n_dof);

            F_glob(index1) = F_glob(index1) + F_lump;
            F_glob(index2) = F_glob(index2) + F_lump;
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

    % Check Singularity
    % if condest(K_free) < 1e-15
    %     warning('Stiffness matrix is singular. Check constraints.');
    % end

    t_solver_start = tic; % <--- [START TIMER 2]

    % Solve
    U_free = K_free \ F_free;

    time_solver = toc(t_solver_start); % <--- [STOP TIMER 2]

    % Reconstruct Global Displacement
    U_glob(free_dof) = U_free;

    En_int = 0.5 * U_glob.' * K_glob * U_glob

    % Calculate Reactions (Using stored F_ext)
    if ~isempty(fix_dof)
        R_glob(fix_dof) = K_glob(fix_dof,:) * U_glob - F_ext(fix_dof);
    end
else
    % Modal Analysis: Return K and F=0
end



%======================================================================
% 7. FORMAT OUTPUTS
%======================================================================
geom.U_nodal = reshape(U_glob, n_dof, []).';
geom.F_nodal = reshape(F_glob, n_dof, []).';
geom.R_nodal = reshape(R_glob, n_dof, []).';
geom.En_int = En_int;
geom.time_assembly=time_assembly;
geom.time_solver=time_solver;
glob.K = K_glob;
glob.F = F_glob;
glob.U = U_glob;
glob.R = R_glob;


end