function PU_nor = PUni_harmonic(mesh_f, mesh_c, S)
% --- 1. Preparación y Sincronización de Nodos ---
[fine_4_coarse, all_coarse_nodes, ~, conteo_vertices] = Coarse_mesh(mesh_f, mesh_c);

coarse_nodes = all_coarse_nodes(:); 
numCoarse = length(coarse_nodes);
boundaryVertices = unique(mesh_f.B(:));
numVertices      = size(mesh_f.V, 1);

% Identificamos la entrada para excluirla (Dirichlet puro)
x_coords = mesh_f.V(:,1);
xmin = min(x_coords);
idx_in = find(abs(x_coords - xmin) < 1e-9);

% IMPORTANTE: Usamos exactamente los mismos nodos que en eigenFun
coarse_nodes = setdiff(all_coarse_nodes(:), idx_in); 
numCoarse = length(coarse_nodes);
PU_all    = zeros(numVertices, numCoarse);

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
    
    % --- 2. Lógica de Frontera Local (RIGOR Q1) ---
    % Identificamos qué nodos son frontera del parche (interiores al dominio)
    is_boundary_patch = (conteo_local(local_nodes) < conteo_vertices(local_nodes));
    
    % Identificamos qué nodos son frontera GLOBAL
    is_boundary_global = ismember(local_nodes, boundaryVertices);
    
    % CRÍTICO: Para que la resina fluya, la PU solo debe ser 0 en la frontera 
    % del parche que NO sea frontera global (excepto la entrada).
    % Si forzamos 0 en la frontera global de salida, la resina no sale.
    dir_nodes = local_nodes(is_boundary_patch & ~is_boundary_global);
    
    % El nodo central siempre es 1
    dir_nodes = unique([dir_nodes; nodo_g]);
    
    idx_dir_loc = glob2loc(dir_nodes);
    idx_int_loc = setdiff(1:nloc, idx_dir_loc);
    
    % --- 3. Extensión Armónica ---
    Sloc = S(local_nodes, local_nodes);
    u_loc = zeros(nloc, 1);
    u_D = zeros(numel(dir_nodes), 1);
    u_D(dir_nodes == nodo_g) = 1;
    
    if ~isempty(idx_int_loc)
        S_II = Sloc(idx_int_loc, idx_int_loc);
        S_ID = Sloc(idx_int_loc, idx_dir_loc);
        rhs_I = -S_ID * u_D;
        u_I = S_II \ rhs_I;
        u_loc(idx_dir_loc) = u_D;
        u_loc(idx_int_loc) = u_I;
    else
        u_loc(idx_dir_loc) = u_D;
    end
    
    u_loc(abs(u_loc) < 1e-12) = 0;
    PU_all(local_nodes, ic) = u_loc;
end

% --- 4. Normalización Robusta ---
suma = sum(PU_all, 2);
PU_nor = zeros(numVertices, numCoarse);
idx_pos = (suma > 1e-12);
PU_nor(idx_pos, :) = PU_all(idx_pos, :) ./ suma(idx_pos);

% PROHIBIDO: PU_nor(boundaryVertices, :) = 0; (Eliminado para permitir flujo)
end