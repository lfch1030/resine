function PU_nor = PUni_harmonic_v2(mesh_f, mesh_c, S)
% --- 1. Sincronización Total (Evita error de índices) ---
[fine_4_coarse, all_coarse_nodes, ~, conteo_vertices] = Coarse_mesh(mesh_f, mesh_c);
coarse_nodes = all_coarse_nodes(:); % NO filtrar; se requieren todos los nodos para la PU
numCoarse = length(coarse_nodes);
numVertices = size(mesh_f.V, 1);
PU_all = zeros(numVertices, numCoarse);

for ic = 1:numCoarse
    nodo_g = coarse_nodes(ic);
    vecindad = find(cellfun(@(c) ismember(nodo_g, c), fine_4_coarse));
    
    conteo_local = zeros(numVertices, 1);
    for k = 1:numel(vecindad)
        nodes_k = fine_4_coarse{vecindad(k)}(:);
        conteo_local(nodes_k) = conteo_local(nodes_k) + 1;
    end
    
    local_nodes = find(conteo_local > 0);
    nloc = numel(local_nodes);
    glob2loc = zeros(numVertices, 1);
    glob2loc(local_nodes) = 1:nloc;
    
    % --- 2. Soporte Compacto Estricto (Rigor Q1) ---
    % Todo nodo en la frontera del parche DEBE ser 0 para garantizar continuidad C0
    is_boundary_patch = (conteo_local(local_nodes) < conteo_vertices(local_nodes));
    dir_nodes = local_nodes(is_boundary_patch);
    dir_nodes = unique([dir_nodes; nodo_g]);
    
    idx_dir_loc = glob2loc(dir_nodes);
    idx_int_loc = setdiff(1:nloc, idx_dir_loc);
    
    % --- 3. Extensión Armónica ---
    Sloc = S(local_nodes, local_nodes);
    u_loc = zeros(nloc, 1);
    u_D = zeros(numel(dir_nodes), 1);
    u_D(dir_nodes == nodo_g) = 1; % Única fuente en el centro del parche
    
    if ~isempty(idx_int_loc)
        % Resolución local: S_II * u_I = -S_ID * u_D
        u_I = Sloc(idx_int_loc, idx_int_loc) \ (-Sloc(idx_int_loc, idx_dir_loc) * u_D);
        u_loc(idx_dir_loc) = u_D;
        u_loc(idx_int_loc) = u_I;
    else
        u_loc = u_D;
    end
    
    PU_all(local_nodes, ic) = u_loc;
end

% --- 4. Normalización Final ---
suma = sum(PU_all, 2);
% Garantiza que en cada nodo la suma de las bases sea exactamente 1
PU_nor = PU_all ./ (suma + (suma < 1e-12)); 
end