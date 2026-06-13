  % ==================== ITERATION_FINEMESH ====================
total_iterations_c = 0;
total_time_steps = 0;

    total_time_steps = total_time_steps + 1;
    
  
    tic;
    k_step = 0; 
for it_fp = 1:max_it_fp
    k_step = it_fp;
    % 1. Lado derecho
    term_transporte = w2 * M_free * theta_n_transp(free);
    term_memoria    = w2 * M_free * beta_c(free);
    term_salida     = deltat * M_out_free * alpha_c(free);

    rhs_fine = term_transporte - term_memoria - term_salida - lifting_term;
    rhs_coarse=R0f' * (rhs_fine);
    % 2. Resolver sistema lineal
    p_new_free_c = L_f0 \ rhs_coarse;

    % 3. Reconstruir vector completo de presión (ORDEN CORRECTO)
    p_c_next = zeros(num_nodes, 1);
    p_c_next(free) = R0f *p_new_free_c;
    p_c_next(idx_GammaI) = p1;

    % Aplicar blindaje del obstáculo sobre la presión reconstruida
    p_c_next(idx_obstaculo) = 0;

    % Proyección de no-negatividad
    p_c_next = max(0, p_c_next);

    % 4. Proyección de Yosida (Variables duales)
    beta_old  = beta_c(free);
    alpha_old = alpha_c(free);
    p_c_next(idx_obstaculo) = 0;
    beta_c(idx_GammaI) = 1;
    beta_c(free)  = max(0, min(1, p_c_next(free) + lam2 * beta_old));
    alpha_c(free) = min(0, p_c_next(free) + lam1 * alpha_old);

    % IMPORTANTE: Blindaje de saturación en el obstáculo
    beta_c(idx_obstaculo) = 0;
    beta_c(idx_GammaI) = 1;   % debe estar al inicio Y después de Yosida
    % 5. Criterio de convergencia
    err_fp = norm(beta_c(free) - beta_old, inf) / (norm(beta_c(free), inf) + 1e-6);
    if err_fp < tol_fp
        break;
    end
end
time_coarse=toc;
theta_coarse = beta_c;
p_coarse = p_c_next;

total_iterations_c = total_iterations_c + k_step;
k_promedio_c = total_iterations_c / total_time_steps;
fprintf('Promedio de iteraciones no lineales (Coarse Grid): %.2f\n', k_promedio_c);