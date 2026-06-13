% ==================== ITERATION_FINEMESH ====================


for it_fp = 1:max_it_fp
    % 1. Lado derecho basado estrictamente en su ecuación integral:
    % RHS = M*theta_n - M*beta_f - dt*M_out*alpha_f - lifting
    term_memoria = w2 * M_free * (theta_n(free) - beta_f(free));
    term_salida  = deltat * M_out_free * alpha_f(free); 
    
    rhs_fine = term_memoria - term_salida - lifting_term;

    % 2. Resolver sistema (L_fact debe ser: w2*M + dt*A + dt*w1*M_out)
    p_new_free = L_fact \ rhs_fine;
  
    % 3. Reconstruir vector completo
    p_fine_next = zeros(num_nodes, 1);
    p_fine_next(free) = p_new_free+ p_lift_fino;
    p_fine_next(idx_GammaI) = p1;
    p_fine_next = max(0, p_fine_next);
    % 4. Proyección de Yosida (Actualización de variables ligadas)
    beta_old  = beta_f(free);
    alpha_old = alpha_f(free);

    % Ajuste de saturación y multiplicador de salida
    beta_f(free)  = max(0, min(1, p_fine_next(free) + lam2 * beta_old));
    alpha_f(free) = min(0,         p_fine_next(free) + lam1 * alpha_old);

    % 5. Criterio de convergencia relativo (Evita estancamiento por escala)
    err_fp = norm(beta_f(free) - beta_old, inf) / (norm(beta_f(free), inf) + 1e-6);

    if err_fp < tol_fp
        break;
    end
end

% Actualización final del paso de tiempo
theta_fine = beta_f;
p_fine= p_fine_next;