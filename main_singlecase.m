clear
clc

% STRUCTURE GEOMETRY AND BOUNDARY
% structure geometry
FEM.package_name = 'DKMQ20';
FEM.num_dof = 5;
FEM.elem_name = '';
FEM.coef_fic = 10^-3;
FEM.normal_type = 'adapt';
FEM.R = 10;
FEM.L = 1;
FEM.h = 0.001;
FEM.R = 10;
FEM.q = 0.1 * FEM.h^3;

% structure boundary
switch FEM.num_dof
    case 6
        FEM.fixity_code = ["";"";"UVWXYZ";""];
    case 5
        FEM.fixity_code = ["";"";"UVW12";""];
end

% generate a structure geometry
FEM.num_mesh1 = 8;
FEM.num_mesh2 = 64;
num_dof = FEM.num_dof;

[FEM,geom,bc]=func_shell_cylind(FEM);

% MATERIAL CONSTITUTIVE
% material 1
prop.mat(1).label = 'isotrop';
prop.mat(1).E = 1000;
prop.mat(1).nu = 0;
prop.mat(1).kappa = 5/6;

% section 1
prop.sec(1).label  = 'Shell';
prop.sec(1).h = FEM.h;

% assign material 1 and section 1 to const.1
prop.constitutive(1) = func_mat_isotrop(prop.mat(1),prop.sec(1));

% apply const.1 to all number of element.
prop.assignID = ones(FEM.num_elems, 1);

% FORCES
% line load
force.nodal=[];
q = 0.1 * FEM.h^3 ;
xyz_start = [0, FEM.R, 0];
xyz_end = [FEM.L, FEM.R, 0];
load_dof = zeros(1,FEM.num_dof);
load_dof(2) = -q;
line_load = apply_nodal_line_load(geom.xyz, xyz_start, xyz_end, load_dof);
force.nodal =[force.nodal; line_load];

% body force
force.body=[zeros(1, FEM.num_dof)]; % body force on dof 1,2,3,..

% LOCAL AXES METHOD
% 1 = element side, option: 1 = side 1-2, 2 = side 1-4
% 2 = axis plane, option: 1 = XZ, 2 = YZ, 3 = XY
% 3 = global axis paralel, option: 1= X axis, 2 = Y axis, 3 = Z axis
FEM.t_method = 3;
FEM.t_option = 1;

% NORMAL VECTOR METHOD
angle_tolerance = 25; % for adapt type
geom = func_calc_normals(geom, angle_tolerance);

% RUN THE MODULE ANALYSIS
[glob, geom] = module_static_energy_new(FEM, geom, bc, prop, force);
[geom, post] = module_stress_recovery_new(FEM, geom, glob, prop);


% NORMALIZE RESULT
% coefficients for normalization
norm_coef = 1; % for uniform load
% archived normalisation factor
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

% locate the specific node for result
xyz_target = [0.5, FEM.R, 0];
res.ID = func_locate_node(xyz_target, geom.xyz);

% Extract displacements for all located nodes
res.val(1,1:3) = geom.U_nodal(res.ID(1), (1:3) ) * norm_coef;
res.time_assembly = geom.time_assembly;
res.time_solver = geom.time_solver;

log_content = "";

num_node = length(res.ID);
stress_node = zeros(num_node, 8);
for i = 1:num_node
    current_node = res.ID(i);
    [elem_ids, local_idxs] = find(geom.conn == current_node);

    % Build the string instead of writing to disk
    log_content = log_content + sprintf('\n--- Stresses at Global Node %d ---\n', current_node);
    log_content = log_content + sprintf('Elem ID | Local Node |     Nxx     |     Nyy     |     Nxy     |     Mxx     |     Myy     |     Mxy     |\n');
    log_content = log_content + sprintf('----------------------------------------------------------------------------------------------------------\n');

    num_conn = length(elem_ids);
    stress_elem = zeros(num_conn, 8);
    for k = 1:num_conn
        e_id = elem_ids(k);
        loc_idx = local_idxs(k);
        stress_elem(k,:) = post.stress_elem{e_id}(loc_idx, :);

        log_content = log_content + sprintf('  %4d  |      %d     | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f |\n', ...
            e_id, loc_idx, ...
            stress_elem(k,1), stress_elem(k,2), stress_elem(k,3), ...
            stress_elem(k,4), stress_elem(k,5), stress_elem(k,6));
    end

    stress_node(i,:) = post.stress_nodal(current_node,:);
    log_content = log_content + sprintf('----------------------------------------------------------------------------------------------------------\n');
    log_content = log_content + sprintf('  AVG   |      -     | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f | %11.2f |\n', ...
        stress_node(i,1), stress_node(i,2), stress_node(i,3), ...
        stress_node(i,4), stress_node(i,5), stress_node(i,6));
    log_content = log_content + sprintf('----------------------------------------------------------------------------------------------------------\n');
end
log_content = log_content + newline;

