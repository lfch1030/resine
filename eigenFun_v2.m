function [eigF, freeNodes, k] = eigenFun_v2(A, M, mesh_f, mesh_c)
[fine_4_coarse, all_coarse_nodes] = Coarse_mesh(mesh_f, mesh_c);
coarse_nodes = all_coarse_nodes(:); % Usar TODOS los nodos
n_coarse = length(coarse_nodes);

% Generar PU para todos los nodos
PU_nor = PUni_harmonic_v2(mesh_f, mesh_c, A); 

numVertices = size(mesh_f.V, 1);
k = 8;
eigF_total = zeros(numVertices, n_coarse * k);

% --- 2. Bucle de Autoproblemas con Sobremuestreo ---
for Hx = 1:n_coarse
    nodo_g = coarse_nodes(Hx);
    pu_col = PU_nor(:, Hx);
    
    % Dominio de soporte original (omega_i)
    vecindad = find(cellfun(@(c) any(c == nodo_g), fine_4_coarse));
    nodes_target = [];
    for idx = vecindad(:)', nodes_target = [nodes_target, fine_4_coarse{idx}(:)']; end
    nodes_target = unique(nodes_target);
    
    % --- CONSTRUCCIÓN DEL DOMINIO EXTENDIDO (omega_i*) ---
    % Se seleccionan elementos que comparten nodos con el parche original
    vec_ext = find(cellfun(@(c) any(ismember(c, nodes_target)), fine_4_coarse));
    nodes_ext = [];
    for idx = vec_ext(:)', nodes_ext = [nodes_ext, fine_4_coarse{idx}(:)']; end
    nodes_ext = unique(nodes_ext);
    
    % --- RESOLUCIÓN EN EL DOMINIO EXTENDIDO ---
    A_ext = A(nodes_ext, nodes_ext);
    M_ext = M(nodes_ext, nodes_ext);
    
    try
        [Vext, D] = eigs(A_ext, M_ext, k, 'smallestabs');
        [~, ord] = sort(diag(D));
        Vext = Vext(:, ord);
        
        % Mapeo de índices de nodes_ext a nodes_target
        [~, loc_in_ext] = ismember(nodes_target, nodes_ext);
        
        for i = 1:size(Vext, 2)
            v_glob = zeros(numVertices, 1);
            % Restricción del autovector al soporte de la PU
            v_glob(nodes_target) = Vext(loc_in_ext, i);
            
            % El producto phi = psi * chi debe ser el normalizado
            phi_ij = v_glob .* pu_col;
            norm_val = sqrt(phi_ij' * M * phi_ij);
            
            if norm_val > 1e-12
                eigF_total(:, (Hx-1)*k + i) = phi_ij / norm_val;
            end
        end
    catch
        % Bloque vacío en caso de fallo numérico
    end
end

idx_in = find(abs(mesh_f.V(:,1) - min(mesh_f.V(:,1))) < 1e-9);
freeNodes = setdiff(1:numVertices, idx_in);
eigF = eigF_total(freeNodes, :);
end