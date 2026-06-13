% ==================== ITERATION_FINEMESH ====================
total_iterations_fine = 0;
total_time_steps = 0;

    total_time_steps = total_time_steps + 1;
    
  
    tic;
    k_step = 0;
for it_fp = 1:max_it_fp
    k_step = it_fp;
    % 1. Lado derecho
    term_transporte = w2 * M_free * theta_n_transp(free);
    term_memoria    = w2 * M_free * beta_f(free);
    term_salida     = deltat * M_out_free * alpha_f(free);
    
    rhs_fine = term_transporte - term_memoria - term_salida - lifting_term;
    
    % 2. Resolver sistema lineal
    p_new_free = L_fact \ rhs_fine;
  
    % 3. Reconstruir vector completo de presión (ORDEN CORRECTO)
    p_fine_next = zeros(num_nodes, 1);
    p_fine_next(free) = p_new_free;
    p_fine_next(idx_GammaI) = p1;
    
    % Aplicar blindaje del obstáculo sobre la presión reconstruida
    p_fine_next(idx_obstaculo) = 0; 
    
    % Proyección de no-negatividad
    p_fine_next = max(0, p_fine_next);

    % 4. Proyección de Yosida (Variables duales)
    beta_old  = beta_f(free);
    alpha_old = alpha_f(free);
    p_fine_next(idx_obstaculo) = 0;


    beta_f(free)  = max(0, min(1, p_fine_next(free) + lam2 * beta_old));
    alpha_f(free) = min(0, p_fine_next(free) + lam1 * alpha_old);
    
    % IMPORTANTE: Blindaje de saturación en el obstáculo
    beta_f(idx_obstaculo) = 0;

    % 5. Criterio de convergencia
    err_fp = norm(beta_f(free) - beta_old, inf) / (norm(beta_f(free), inf) + 1e-6);
    if err_fp < tol_fp
        break;
    end
end
time_fine=toc;
theta_fine = beta_f;
p_fine = p_fine_next;

total_iterations_fine = total_iterations_fine + k_step;
k_promedio_fine = total_iterations_fine / total_time_steps;
fprintf('Promedio de iteraciones no lineales (Fine Grid): %.2f\n', k_promedio_fine);