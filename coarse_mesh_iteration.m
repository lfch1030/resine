% ==================== COARSE_MESH_ITERATION ====================

for it_fp = 1:max_it_fp

    % 1. Construir lado derecho puramente físico en malla fina
    term_memoria = w2*M_free * (theta_n(free) - beta_f(free));
    term_salida  = deltat * M_out_free * alpha_f(free); 

    rhs_coarse = term_memoria - term_salida-lifting_term;

    % 2. Proyección ESTRICTA (Sin restar lifting_term)
    % Dado que la cancelación de la frontera ya está implícita en la extensión armónica
    rhs_red = R0f' * (rhs_coarse);
    p_c_coeffs = L_f0 \ rhs_red;

    % 4. Reconstrucción afín en espacio fino
    p_fine_next = zeros(num_nodes, 1);
    p_fine_next(free) = R0f * p_c_coeffs+ p_lift_fino;
    p_fine_next(idx_GammaI) = p1;

    % 5. TRUNCAMIENTO FÍSICO
   p_fine_next = max(0, p_fine_next);

    % 6. Proyección de Yosida
    beta_old  = beta_f(free);
    alpha_old = alpha_f(free);

    beta_f(free)  = max(0, min(1, p_fine_next(free) + lam2 * beta_old));
    alpha_f(free) = min(0,         p_fine_next(free) + lam1 * alpha_old);
    
   % 7. Cálculo del error del punto fijo (normalizado)
    err_fp = norm(beta_f(free) - beta_old, inf) / (norm(beta_f(free), inf) + 1e-6);

    if err_fp < tol_fp
        break;
    end
end

% ====================== SALIDA ======================
theta_coarse = beta_f;
p_coarse     = p_fine_next;
