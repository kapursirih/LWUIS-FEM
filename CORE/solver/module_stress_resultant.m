function [geom] = module_stress_resultant(FEM, geom, glob, prop)
% MODULE_STRESS_RECOVERY Calculates Element Stresses and Strains
%--------------------------------------------------------------------------
% Performs:
% 1. Dynamic Element Loading for Stress (Looks for _S functions)
% 2. Element-by-Element extraction of nodal displacements
% 3. Calculation of stresses and strains at integration points/nodes
%--------------------------------------------------------------------------

%======================================================================
% 1. UNPACK INPUTS
%======================================================================
elem_name = FEM.elem_name;
num_dof     = FEM.num_dof;

prop_constitutive = prop.constitutive;
prop_ID = prop.assignID;

misc.coef_fic = FEM.coef_fic;
misc.t_method = FEM.t_method;
misc.t_option = FEM.t_option;
misc.num_dof = FEM.num_dof;

xyz   = geom.xyz;
conn  = geom.conn;

normal  = [];
if isfield(geom, 'normal') && ~isempty(geom.normal)
    normal = geom.normal;
end

% Global Displacements
U_glob = glob.U;

% System Sizes
n_node          = size(xyz, 1);
n_elem          = size(conn, 1);

%======================================================================
% 2. DYNAMIC FUNCTION HANDLES
%======================================================================
prefix = '';
if isfield(FEM, 'package_name') && ~isempty(FEM.package_name)
    prefix = [FEM.package_name, '.'];
    elem_name = '';
end

name_S = [prefix, 'el_', elem_name, '_S'];

try
    handle_S = str2func(name_S);
catch
    error(['Stress function not found: %s. \n' ...
        'You must create this function to calculate stresses.'], name_S);
end

%======================================================================
% 3. STRESS CALCULATION LOOP
%======================================================================
fprintf('Starting stress recovery for %d elements...\n', n_elem);
time_stress_start = tic;

geom.s_elem = cell(n_elem, 1);
geom.e_elem = cell(n_elem, 1);

nodal_s_sum = zeros(n_node, 8);
node_count       = zeros(n_node, 1);
% ----------------------------------------------

for idx = 1:n_elem
    conn_idx = conn(idx,:);
    xyz_elem   = xyz(conn_idx,:);
    normal_elem = squeeze(normal(idx, :, :));
    prop_constitute_elem = prop_constitutive(prop_ID(idx));

    dof_idx = (conn_idx-1)*num_dof + (1:num_dof).';
    dof_idx = dof_idx(:);
    
    U_elem = U_glob(dof_idx);
    
    % Calculate Stress and Strain (Elemental)
    [s_elem, e_elem] = handle_S(xyz_elem, U_elem, prop_constitute_elem, normal_elem, misc);
    
    % Store the raw elemental results
    geom.s_elem{idx} = s_elem;
    geom.e_elem{idx} = e_elem;
    
    % Accumulate for Nodal Averaging
    nodal_s_sum(conn_idx, :) = nodal_s_sum(conn_idx, :) + s_elem;
    
    % Count that these nodes have been touched by another element
    node_count(conn_idx) = node_count(conn_idx) + 1;
end

% Calculate the Final Averaged Nodal Stress
geom.s_nodal = nodal_s_sum ./ node_count;

geom.time_stress = toc(time_stress_start);
fprintf('Stress recovery completed in %.3f seconds.\n', geom.time_stress);
end