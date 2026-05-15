function [geom, post] = module_stress_recovery(FEM, geom, glob, mat)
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
% FEM Parameters
elem_name = FEM.elem_name;
num_dof     = FEM.num_dof;
coef_fic  = FEM.coef_fic;

% Geometry
xyz   = geom.xyz;
conn  = geom.conn;
t_ref = geom.t_ref;

normal_type = lower(FEM.normal_type);
normal = [];
if strcmp(normal_type, 'avg') && isfield(geom, 'normal_avg')
    normal = geom.normal_avg;
elseif strcmp(normal_type, 'ril') && isfield(geom, 'normal_ril')
    normal = geom.normal_ril;
end

% Global Displacements
U_glob = glob.U;

% System Sizes
n_elem = size(conn, 1);

%======================================================================
% 2. DYNAMIC FUNCTION HANDLES
%======================================================================
prefix = '';
if isfield(FEM, 'package_name') && ~isempty(FEM.package_name)
    prefix = [FEM.package_name, '.'];
    elem_name = '';
end

% We are looking for the Stress function (e.g., el_DKMQ24_S)
name_S = [prefix, 'el_', elem_name, '_S'];

try
    handle_S = str2func(name_S);
catch
    error(['Stress function not found: %s. \n' ...
        'You must create this function to calculate stresses.'], name_S);
end
% ... [Keep your Section 1 and 2 exactly the same] ...

%======================================================================
% 3. STRESS CALCULATION LOOP
%======================================================================
disp(['Starting stress recovery for ', num2str(n_elem), ' elements...']);
t_stress_start = tic;

post.stress_elem = cell(n_elem, 1);
post.strain_elem = cell(n_elem, 1);

% --- NEW: Initialize Nodal Averaging Arrays ---
num_nodes = size(geom.xyz, 1);
% Assuming your stress vector has 3 components (e.g., Sxx, Syy, Sxy)
% Change the '3' if your element outputs more (like Von Mises, principal, etc.)
nodal_stress_sum = zeros(num_nodes, 8); 
node_count       = zeros(num_nodes, 1);
% ----------------------------------------------

for idx = 1:n_elem
    conn_idx = conn(idx,:);
    xyz_elem   = xyz(conn_idx,:);
    
    normal_elem = [];
    if ~isempty(normal)
        normal_elem = normal(conn_idx,:);
    end
    
    dof_idx = (conn_idx-1)*num_dof + (1:num_dof).';
    dof_idx = dof_idx(:);
    
    U_e = U_glob(dof_idx);
    
    % Calculate Stress and Strain (Elemental)
    [stress_e, strain_e] = handle_S(xyz_elem, U_e, mat, normal_elem, t_ref, coef_fic);
    
    % Store the raw elemental results
    post.stress_elem{idx} = stress_e;
    post.strain_elem{idx} = strain_e;
    
    % --- NEW: Accumulate for Nodal Averaging ---
    % Add this element's nodal stresses to the global sum
    nodal_stress_sum(conn_idx, :) = nodal_stress_sum(conn_idx, :) + stress_e;
    
    % Count that these nodes have been touched by another element
    node_count(conn_idx) = node_count(conn_idx) + 1;
    % -------------------------------------------
end

% --- NEW: Calculate the Final Averaged Nodal Stress ---
% Divide the sum by the number of elements sharing each node
post.stress_nodal = nodal_stress_sum ./ node_count;
% ------------------------------------------------------

post.time_stress = toc(t_stress_start);
disp(['Stress recovery completed in ', num2str(post.time_stress), ' seconds.']);
end