close all;

%% ====================== INICIALIZACIÓN ======================
num_nodes = size(M, 1);
alpha_n   = zeros(num_nodes, 1);
beta_n    = zeros(num_nodes, 1);
theta_n   = zeros(num_nodes, 1);
Neig_min  = 2;
Neig_max  = 6;

free = freeNodes;

% Operadores
M_free     = M(free, free);
M_out_free = M_out(free, free);
A_free     = A(free, free);
Lf_free    = Lf(free, free);

x_coords   = mesh_f.V(:,1);
idx_GammaI = find(abs(x_coords - xmin) < 1e-9);
idx_GammaO = find(abs(x_coords - xmax) < 1e-9);
p1         = 1;


lifting_term = Lf(free, idx_GammaI) * (p1 * ones(length(idx_GammaI), 1));
f_lift       = lifting_term;

L_fact = decomposition(Lf_free, 'chol');
p_lift_fino  = L_fact \ -f_lift;   % correcto: sin negativo

% Parámetros
max_it_fp  = 100;
tol_fp     = 1e-9;
TotalSteps = 10;
snap_steps = TotalSteps*[.2, .4, .7, 1];
snap_steps=int32(snap_steps);
% Asegura que el último paso esté incluido
n_snaps    = length(snap_steps);

%% ====================== SNAPSHOTS ======================

snap_col      = 0;
snap_times    = zeros(1, n_snaps);
snap_p_fine   = zeros(num_nodes, n_snaps);
snap_s_fine   = zeros(num_nodes, n_snaps);
snap_p_coarse = zeros(num_nodes, n_snaps);
snap_s_coarse = zeros(num_nodes, n_snaps);

all_pC = zeros(num_nodes, Neig_max - Neig_min + 1);
all_sC = zeros(num_nodes, Neig_max - Neig_min + 1);

%% ====================== BUCLE FINO ======================
alpha_n_prev_f = zeros(num_nodes, 1);
theta_n_prev_f = zeros(num_nodes, 1);
beta_n_f       = zeros(num_nodes, 1);
alpha_n_f      = zeros(num_nodes, 1);

for itime = 1:TotalSteps

    theta_n = theta_n_prev_f;
    theta_n(idx_GammaI) = 1;
    beta_f  = beta_n_f;
    alpha_f = alpha_n_f;
    beta_f(idx_GammaI) = 1;

    iteration_finemesh;

    p_fine     = p_fine_next;
    theta_fine = beta_f;

    % Actualización estado fino
    beta_n_f       = beta_f;
    alpha_n_f      = alpha_f;
    theta_n_prev_f = theta_fine;
    alpha_n_prev_f = alpha_f;

    % PlotSolution_sat(theta_fine, mesh_f, mesh_c, 11, ...
    %     'Saturation fine solution', ...
    %     Medium, Contrast, Neig_max, 2, type_problem, itime, mesh_type(1:4));

    if ismember(itime, snap_steps)
        snap_col = snap_col + 1;
        snap_times(snap_col)      = itime * deltat;
        snap_p_fine(:, snap_col)  = p_fine;
        snap_s_fine(:, snap_col)  = theta_fine;
        fprintf('Fine snapshot %d | t=%.4f\n', snap_col, itime*deltat);
    end
end

%% ====================== BUCLE COARSE ======================
% Estado completamente independiente del fino
alpha_n_prev_c = zeros(num_nodes, 1);
theta_n_prev_c = zeros(num_nodes, 1);
beta_n_c       = zeros(num_nodes, 1);
alpha_n_c      = zeros(num_nodes, 1);

snap_col = 0;   % reiniciar contador

for itime = 1:TotalSteps

    fprintf('\n--- Coarse paso %d | t=%.4f ---\n', itime, itime*deltat);

    for n_eig4N = Neig_min:Neig_max
        index = n_eig4N - Neig_min + 1;

        % Base espectral
        idx_select = mod(0:size(eigF,2)-1, k) < n_eig4N;
        R0f_raw    = eigF(:, idx_select);
        normas     = sqrt(sum(R0f_raw.^2, 1));
        R0f        = R0f_raw(:, normas > 1e-10);
        % Enriquecimiento con lifting
        R0f = [R0f, p_lift_fino];          % enriquecimiento
        L_f0 = R0f' * Lf_free * R0f;      % ahora incluye el lifting
        L_f0 = (L_f0 + L_f0') / 2;
        
        try
             L_fact0 = decomposition(L_f0, 'chol');
        catch
             L_fact0 = decomposition(L_f0);
            fprintf('Advertencia: Se usó descomposición LU por pérdida de positividad.\n');
        end

       
        theta_n = theta_n_prev_c;
        theta_n(idx_GammaI) = 1;
        beta_f  = beta_n_c;
        alpha_f = alpha_n_c;
        beta_f(idx_GammaI) = 1;

        coarse_mesh_iteration;

        all_pC(:, index) = p_coarse;
        all_sC(:, index) = theta_coarse;

        % Residuo autónomo (sin comparar con fino)
        rhs_ref = w2 * M_free * (theta_n_prev_c(free) - theta_coarse(free)) ...
            - deltat * M_out_free * alpha_n_prev_c(free) - f_lift;
        res_val = norm(Lf_free * p_coarse(free) - rhs_ref);
        fprintf('  Li=%d | res=%.4e\n', n_eig4N, res_val);
    end

    % Actualización estado coarse (desde Li=Neig_max)
    beta_n_c       = theta_coarse;
    alpha_n_c      = alpha_f;
    theta_n_prev_c = theta_coarse;
    alpha_n_prev_c = alpha_f;

    % PlotSolution_sat(theta_coarse, mesh_f, mesh_c, 12, ...
    %     ['Saturation coarse $L_i=' num2str(Neig_max) '$'], ...
    %     Medium, Contrast, Neig_max, 2, type_problem, itime, mesh_type(1:4));

    if ismember(itime, snap_steps)
        snap_col = snap_col + 1;
        snap_times(snap_col)        = itime * deltat;
        snap_p_coarse(:, snap_col)  = all_pC(:, end);
        snap_s_coarse(:, snap_col)  = all_sC(:, end);
        fprintf('Coarse snapshot %d | t=%.4f\n', snap_col, itime*deltat);
    end
end

%% ====================== ERRORES ======================
exactP = snap_p_fine(:, end);
exactS = snap_s_fine(:, end);

L2_Exact_p = sqrt(exactP' * M * exactP);
H1_Exact_p = sqrt(exactP' * A * exactP);
L2_Exact_s = sqrt(exactS' * M * exactS);
L1_Exact_s = sum(abs(exactS) .* diag(M));

Matrix_error = zeros(Neig_max - Neig_min + 1, 5);
for i = 1:size(all_pC, 2)
    eP = all_pC(:,i) - exactP;
    eS = all_sC(:,i) - exactS;
    L2_p   = sqrt(eP' * M * eP);
    H1_p   = sqrt(eP' * A * eP);
    L1_s   = sum(abs(eS) .* diag(M));
    Linf_s = norm(eS, inf);
    Matrix_error(i,:) = [i+Neig_min-1, 100*L2_p/L2_Exact_p, ...
        100*H1_p/H1_Exact_p, 100*L1_s/L1_Exact_s, Linf_s];
end

fprintf('\n  Li    L2%%_p    H1%%_p    L1%%_s    Linf_s\n');
disp(full(Matrix_error));

%% ====================== FIGURA EVOLUCIÓN ======================
plot_evolution;