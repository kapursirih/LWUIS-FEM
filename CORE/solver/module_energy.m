function [geom] = module_energy(FEM, geom, glob)

Ke_cache = glob.Ke_cache;
U = glob.U;
num_dof = FEM.num_dof;
num_Ke_cache = glob.num_Ke_cache;

conn  = geom.conn;
num_elems = FEM.num_elems;

% Energy Calculation
t_energy_start = tic; % <--- [START TIMER 2]
fprintf('Calculating energy for %d elements...\n', num_elems);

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

for idx = 1:num_elems
    % Extract Element Data
    ni = conn(idx,:);

    % Global DOF Indices
    index = (ni-1)*num_dof + (1:num_dof).';
    index = index(:);

    u_e = U(index);

    if num_Ke_cache == 1
        Ke = Ke_cache{idx, 1};
        En    = En + 0.5 * u_e.' * Ke   * u_e;
    elseif num_Ke_cache == 5
        Ke = Ke_cache{idx, 1};
        Km = Ke_cache{idx, 2};
        Kb = Ke_cache{idx, 3};
        Ks = Ke_cache{idx, 4};
        Kmb = Ke_cache{idx, 5};

        En    = En + 0.5 * u_e.' * Ke   * u_e;
        En_m  = En_m   + 0.5 * u_e.' * Km   * u_e;
        En_b  = En_b   + 0.5 * u_e.' * Kb   * u_e;
        En_s  = En_s   + 0.5 * u_e.' * Ks   * u_e;
        En_mb = En_mb  + 0.5 * u_e.' * Kmb  * u_e;
    elseif num_Ke_cache == 17
        Ke = Ke_cache{idx, 1};
        Km = Ke_cache{idx, 2};
        Kb = Ke_cache{idx, 3};
        Ks = Ke_cache{idx, 4};
        Kmb = Ke_cache{idx, 5};
        K_u = Ke_cache{idx, 6};
        K_dlt = Ke_cache{idx, 7};
        K_u_dlt = Ke_cache{idx, 8};
        Kb_u = Ke_cache{idx, 9};
        Kb_dlt = Ke_cache{idx, 10};
        Ks_u = Ke_cache{idx, 11};
        Ks_dlt = Ke_cache{idx, 12};
        Kmb_u = Ke_cache{idx, 13};
        Kmb_dlt = Ke_cache{idx, 14};
        Kb_u_dlt = Ke_cache{idx, 15};
        Ks_u_dlt = Ke_cache{idx, 16};
        Kmb_u_dlt = Ke_cache{idx, 17};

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
time_energy = toc(t_energy_start); % <--- [STOP TIMER 2]
fprintf('Energy calculation completed in %.3f seconds.\n', time_energy);


% Save Detailed Energy
geom.En       = zeros(1);           % Total
geom.En_c     = zeros(1,4);         % Coupling
geom.En_cs    = zeros(1,3);
geom.En_m     = zeros(1);
geom.En_b     = zeros(1,3);
geom.En_s     = zeros(1,3);
geom.En_mb    = zeros(1,3);

if num_Ke_cache == 1
    geom.En     = En;        % Total
elseif num_Ke_cache == 5
    geom.En     = En;        % Total
    geom.En_c   = [En_m, En_b, En_s, En_mb];         % Coupling
elseif num_Ke_cache == 17
    geom.En     = En;        % Total
    geom.En_c   = [En_m, En_b, En_s, En_mb];         % Coupling
    geom.En_cs  = [En_u, En_dlt, En_u_dlt];
    geom.En_b   = [En_b_u, En_b_dlt, En_b_u_dlt];
    geom.En_s   = [En_s_u, En_s_dlt, En_s_u_dlt];
    geom.En_mb  = [En_mb_u, En_mb_dlt, En_mb_u_dlt];
end

