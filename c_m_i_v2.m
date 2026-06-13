%% ==================== COARSE_MESH_ITERATION ====================
% Variables requeridas:
%   R0f          : [modos espectrales | p_lift_fino]  (lifting ya incluido)
%   S0           : R0f' * Lf_free * R0f
%   f_lift       : Lf(free, idx_GammaI) * p1  (vector, NO negado)
%   theta_n      : saturación inicial del paso (theta_n_snap)
%   beta_f       : inicialización = theta_n_snap
%   alpha_f      : inicialización = alpha_n_snap
%   M_free, M_out_free, Lf_free
%   w2, deltat, lam1, lam2, tol_fp, max_it_fp
%   low_perm_mask, idx_GammaI, p1, num_nodes, free

n_basis = size(R0f, 2);

for it_fp = 1:max_it_fp

    % --- 1. RHS físico en espacio fino ---
    term_memoria = w2 * M_free * (theta_n(free) - beta_f(free));
    term_salida  = deltat * M_out_free * alpha_f(free);
    rhs_phys     = term_memoria - term_salida;

    % --- 2. Proyección al espacio reducido ---
    % Se resta f_lift porque p_lift_fino (última columna de R0f) satisface
    % la condición de frontera — ver Proposición 1 del paper.
    % Sin esta resta el sistema reducido es inconsistente con el operador S0.
    rhs_red = R0f' * (rhs_phys - f_lift);

    % --- 3. Resolver sistema reducido ---
    p_c_coeffs = S0 \ rhs_red;

    % --- 4. Reconstrucción ---
    % R0f * p_c_coeffs ya incluye la contribución del lifting
    % porque p_lift_fino es la última columna de R0f.
    % NO sumar p_lift_fino de nuevo.
    p_fine_next             = zeros(num_nodes, 1);
    p_fine_next(free)       = R0f * p_c_coeffs;
    p_fine_next(idx_GammaI) = p1;

    % --- 5. Restricción del obstáculo ---
    p_fine_next(low_perm_mask) = 0;
    beta_f(low_perm_mask)      = 0;
    alpha_f(low_perm_mask)     = 0;

    % --- 6. Proyección de Yosida ---
    beta_old  = beta_f(free);
    alpha_old = alpha_f(free);

    beta_f(free)  = max(0, min(1, p_fine_next(free) + lam2 * beta_old));
    alpha_f(free) = min(0,         p_fine_next(free) + lam1 * alpha_old);

    % --- 7. Convergencia ---
    err_fp = norm(beta_f(free) - beta_old, inf) / ...
             (norm(beta_f(free), inf) + 1e-10);

    if err_fp < tol_fp
        break;
    end
end

% --- Salidas ---
p_coarse     = p_fine_next;
theta_coarse = beta_f;

fprintf('  PF coarse: %2d iter | err = %.2e | Li = %d\n', it_fp, err_fp, n_basis);