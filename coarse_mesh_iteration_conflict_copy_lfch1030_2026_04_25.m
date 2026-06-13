%% ==================== ITERATION_COARSE (GMsFEM) - CORREGIDO Q1 ====================
beta_f  = beta_n; 
alpha_f = alpha_n;

% 1. ELIMINAR PRE-CÁLCULO DEL LIFTING AQUÍ (Genera confusión de signos)
% El lifting ya está integrado en R0f a través del script principal.

for it_fp = 1:max_it_fp
    % 2. Lado derecho TOTAL (Física del problema)
    % Incluimos la memoria temporal de la saturación
    rhs_transitorio = (w2/deltat) * M_free * (theta_n(free) - beta_f(free)) ...
                    - w1 * M_out_free * alpha_f(free);
    
    % 3. PROYECCIÓN COMPLETA
    % f_lift inyecta el p=1. rhs_transitorio inyecta la dinámica.
    % Como R0f ahora incluye p_lift_fino, S0 sabe resolver ambos.
    rhs_total_red = R0f' * (rhs_transitorio - f_lift); 
    p_c_coeffs = S0 \ rhs_total_red;
    
    % 4. RECONSTRUCCIÓN ÚNICA
    p_fine_next = zeros(num_nodes, 1);
    
    % IMPORTANTE: Solo usamos p_c_coeffs porque R0f ya tiene 
    % la capacidad de representar el lifting por sí misma (la base extra).
    p_fine_next(free) = R0f * p_c_coeffs; 
    p_fine_next(idx_GammaI) = p1; 
    
    % 5. Restricción del obstáculo
    p_fine_next(low_perm_mask) = 0;
    
    % 6. Actualización de Yosida (Igual)
    beta_old = beta_f(free);
    p_vals = p_fine_next(free);
    
   beta_f(free) = max(0, min(1, p_vals + lam2 * beta_old));
    alpha_f(free) = min(0, p_vals / lam1 + alpha_old);
    
    % Limpieza del obstáculo
    beta_f(low_perm_mask) = 0;
    
    err_fp = max(norm(beta_f(free) - beta_old, inf));
    if err_fp < tol_fp, break; end
end

theta_coarse = beta_f;  
p_coarse = p_fine_next;