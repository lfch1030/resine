close all;

%% ====================== INICIALIZACIÓN ======================
num_nodes = size(M, 1);
alpha_n   = zeros(num_nodes, 1);
beta_n    = zeros(num_nodes, 1);
theta_n   = zeros(num_nodes, 1);
Neig_min  = 5;
Neig_max  = 8;

free = freeNodes;

% Operadores
M_free     = MnK(free, free);
M_out_free = M_out(free, free);
A_free     = A(free, free);
Lf_free    = Lf(free, free);

x_coords   = mesh_f.V(:,1);
idx_GammaI = find(abs(x_coords - xmin) < 1e-9);
idx_GammaO = find(abs(x_coords - xmax) < 1e-9);
p1         = 1;

% Lifting
lifting_term = Lf(free, idx_GammaI) * (p1 * ones(length(idx_GammaI), 1));
f_lift       = lifting_term;
f_lift_ini   = A(free, idx_GammaI) * (p1 * ones(length(idx_GammaI), 1));

L_fact      = decomposition(Lf_free, 'chol');
p_lift_fino = L_fact \ -f_lift;

% Parámetros
max_it_fp  = 100;
tol_fp     = 1e-9;
TotalSteps = 20;
snap_steps = [2,  3, 20];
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
p_fine         = zeros(num_nodes, 1);

% CORRECCIÓN 1: inicializar theta_fine antes del bucle
% para que la visualización en itime=2 no use una variable inexistente
theta_fine     = zeros(num_nodes, 1);

% Pre-cálculos
x_nodes  = mesh_f.V(:,1);
y_nodes  = mesh_f.V(:,2);
xmin_val = min(x_nodes);
N_side   = sqrt(num_nodes);
ux_vec   = linspace(xmin_val, max(x_nodes), N_side);
uy_vec   = linspace(min(y_nodes), max(y_nodes), N_side);
[X_grid, Y_grid] = meshgrid(ux_vec, uy_vec);
X_grid_t = X_grid';
Y_grid_t = Y_grid';

for itime = 1:TotalSteps

    if mod(itime, 2) == 0
        PlotSolution_sat(theta_fine, mesh_f, mesh_c, 11, ...
            'Saturation fine solution', ...
            Medium, Contrast, Neig_max, 2, type_problem, itime, mesh_type(1:4));
    end

    % Estado anterior
    theta_old = theta_n_prev_f;
    theta_old(idx_GammaI) = 1;

    % Método de características
    [ux, uy, k_nodos] = getDarcyVelocity(p_fine, mesh_f, k1perm);
    x_back = x_nodes - deltat * ux;
    y_back = y_nodes - deltat * uy;

    Theta_grid = flipud(reshape(theta_old, N_side, N_side)');
    F = griddedInterpolant(X_grid_t, Y_grid_t, Theta_grid', 'linear', 'nearest');
    theta_n_transp = F(x_back, y_back);

    mask_nan = isnan(theta_n_transp);
    theta_n_transp(mask_nan & x_back <= xmin_val) = 1;
    theta_n_transp(mask_nan) = 0;

    idx_obstaculo = k_nodos;   % CORRECCIÓN 2: k_nodos ya es máscara lógica
                               % (getDarcyVelocity devuelve logical, no índices)
    theta_n_transp(idx_obstaculo) = 0;
    theta_n_transp(idx_GammaI)    = 1;

    % Punto fijo
    beta_f  = beta_n_f;
    alpha_f = alpha_n_f;
    beta_f(idx_GammaI) = 1;

    iteration_finemesh_v2;

    % Actualización
    p_fine         = p_fine_next;
    theta_fine     = beta_f;
    beta_n_f       = beta_f;
    alpha_n_f      = alpha_f;
    theta_n_prev_f = theta_fine;
    alpha_n_prev_f = alpha_f;

    if ismember(itime, snap_steps)
        snap_col = snap_col + 1;
        snap_times(snap_col)     = itime * deltat;
        snap_p_fine(:, snap_col) = p_fine;
        snap_s_fine(:, snap_col) = theta_fine;
        fprintf('Fine snapshot %d | t=%.4f\n', snap_col, itime*deltat);
    end
end

%% ====================== BUCLE COARSE ======================
alpha_n_prev_c = zeros(num_nodes, 1);
theta_n_prev_c = zeros(num_nodes, 1);
beta_n_c       = zeros(num_nodes, 1);
alpha_n_c      = zeros(num_nodes, 1);

% CORRECCIÓN 3: inicializar theta_coarse antes del bucle coarse
theta_coarse   = zeros(num_nodes, 1);

% Inicialización de presión coarse con problema elíptico puro
idx_select_init = mod(0:size(eigF,2)-1, k) < Neig_max;
R0f_init        = eigF(:, idx_select_init);
normas_init     = sqrt(sum(R0f_init.^2, 1));
R0f_init        = R0f_init(:, normas_init > 1e-10);
R0f_init        = [R0f_init, p_lift_fino];

S0_init  = R0f_init' * A_free * R0f_init;
S0_init  = (S0_init + S0_init') / 2;
rhs_init = R0f_init' * (-f_lift_ini);
c_init   = S0_init \ rhs_init;

p_coarse_prev             = zeros(num_nodes, 1);
p_coarse_prev(free)       = R0f_init * c_init;
p_coarse_prev(idx_GammaI) = p1;
p_coarse_prev             = max(0, p_coarse_prev);

snap_col = 0;

for itime = 1:TotalSteps

    % Características con presión coarse del paso anterior
    [ux, uy, k_nodos] = getDarcyVelocity(p_coarse_prev, mesh_f, k1perm);
    x_back = x_nodes - deltat * ux;
    y_back = y_nodes - deltat * uy;

    theta_n_prev_c(idx_GammaI) = 1;
    Theta_grid = flipud(reshape(theta_n_prev_c, N_side, N_side)');
    F = griddedInterpolant(X_grid_t, Y_grid_t, Theta_grid', 'linear', 'nearest');
    theta_n_transp = F(x_back, y_back);

    mask_nan = isnan(theta_n_transp);
    theta_n_transp(mask_nan & x_back <= xmin_val) = 1;
    theta_n_transp(mask_nan) = 0;

    idx_obstaculo = k_nodos;   
    theta_n_transp(idx_obstaculo) = 0;
    theta_n_transp(idx_GammaI)    = 1;

    for n_eig4N = Neig_min:Neig_max
        index = n_eig4N - Neig_min + 1;

        idx_select = mod(0:size(eigF,2)-1, k) < n_eig4N;
        R0f_raw    = eigF(:, idx_select);
        normas     = sqrt(sum(R0f_raw.^2, 1));
        R0f        = R0f_raw(:, normas > 1e-10);
        R0f        = [R0f, p_lift_fino];

        L_f0 = R0f' * Lf_free * R0f;
        L_f0 = (L_f0 + L_f0') / 2;

        beta_c  = beta_n_c;
        alpha_c = alpha_n_c;
        beta_c(idx_GammaI) = 1;

        coarse_mesh_iteration_v2;

        all_pC(:, index) = p_coarse;
        all_sC(:, index) = theta_coarse;
    end

    % Actualización estado coarse
    beta_n_c       = theta_coarse;
    alpha_n_c      = alpha_c;
    theta_n_prev_c = theta_coarse;
    alpha_n_prev_c = alpha_c;
    p_coarse_prev  = all_pC(:, end);

    if mod(itime, 2) == 0
        PlotSolution_sat(theta_coarse, mesh_f, mesh_c, 12, ...
            ['Saturation coarse $L_i=' num2str(Neig_max) '$'], ...
            Medium, Contrast, Neig_max, 2, type_problem, itime, mesh_type(1:4));
    end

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
    Matrix_error(i,:) = [i + Neig_min - 1, ...
                         100*L2_p/L2_Exact_p, ...
                         100*H1_p/H1_Exact_p, ...
                         100*L1_s/L1_Exact_s, ...
                         Linf_s];
end

fprintf('\n  Li    L2%%_p    H1%%_p    L1%%_s    Linf_s\n');
disp(full(Matrix_error));
matrix_error_for_latex;
%% ====================== FIGURA EVOLUCIÓN ======================
plot_evolution;