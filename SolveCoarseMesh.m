function [p_coarse, theta_coarse, it_fp] = SolveCoarseMesh(R0f, S0, theta_n_snapshot, alpha_n_snapshot, ...
                                                           p_lift_fino, p1, M_free, M_out_free, ...
                                                           free, idx_GammaI, num_nodes, deltat, ...
                                                           lam1, lam2, tol_fp, max_it_fp)
    % Inicialización local (aislada de la malla fina)
    beta_f  = theta_n_snapshot; 
    alpha_f = alpha_n_snapshot; 
    n_basis = size(R0f, 2);

    for it_fp = 1:max_it_fp
        % 1. RHS físico basado en el snapshot del tiempo anterior
        term_memoria = M_free * (theta_n_snapshot(free) - beta_f(free));
        term_salida  = deltat * M_out_free * alpha_f(free);
        rhs_phys     = term_memoria - term_salida;

        % 2. Proyección al espacio reducido
        rhs_coarse = R0f' * rhs_phys;

        % 3. Solución en el subespacio
        p_c_coeffs = S0 \ rhs_coarse;

        % 4. Reconstrucción fina
        p_fine_next = zeros(num_nodes, 1);
        p_fine_next(free) = R0f * p_c_coeffs + p_lift_fino;
        p_fine_next(idx_GammaI) = p1;
        p_fine_next = max(0, p_fine_next);

        % 5. Proyección de Yosida local
        beta_old  = beta_f(free);
        alpha_old = alpha_f(free);
        
        beta_f(free)  = max(0, min(1, p_fine_next(free) + lam2 * beta_old));
        alpha_f(free) = min(0,         p_fine_next(free) + lam1 * alpha_old);

        % 6. Convergencia
        err_fp = norm(beta_f(free) - beta_old, inf) / (norm(beta_f(free), inf) + 1e-10);
        if err_fp < tol_fp, break; end
    end
    
    p_coarse = p_fine_next;
    theta_coarse = beta_f;
end