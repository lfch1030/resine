function [eigF, freeNodes, k] = eigenFun(S, M, mesh_f, mesh_c)
% --- 1. Definición Precisa de Fronteras ---
numVertices = size(mesh_f.V, 1);
x_coords = mesh_f.V(:,1);
xmin = min(x_coords); xmax = max(x_coords);

% Fronteras específicas
idx_in  = find(abs(x_coords - xmin) < 1e-9); % Entrada (Dirichlet p1)
idx_out = find(abs(x_coords - xmax) < 1e-9); % Salida (Seepage/Libre)

% Nodos Libres Globales: Interiores + Salida + Paredes (Arriba/Abajo)
% SOLO quitamos la entrada Dirichlet pura.
freeNodes = setdiff(1:numVertices, idx_in); 

% --- 2. Nodos Gruesos para Bases ---




k = 8;

% La PU armónica debe usar la matriz de rigidez original S o Lf

PU_nor = PUni_harmonic(mesh_f, mesh_c, S);

[fine_4_coarse, all_coarse_nodes, ~, ~] = Coarse_mesh(mesh_f, mesh_c);
idx_in = find(abs(mesh_f.V(:,1) - min(mesh_f.V(:,1))) < 1e-9);
coarse_nodes_to_use = setdiff(all_coarse_nodes(:), idx_in); 
n_coarse = length(coarse_nodes_to_use);
k = 8;

% Aseguramos el tamaño total EXACTO (bloques de k)
eigF_total = zeros(numVertices, n_coarse * k);

for Hx = 1:n_coarse
    nodo_g = coarse_nodes_to_use(Hx);
    
    % Buscamos la columna de la PU (id_col_pu es Hx si PU se filtró igual)
    id_col_pu = Hx; 
    pu_col = PU_nor(:, id_col_pu);
    
    % Localización del parche
    vecindad = find(cellfun(@(c) any(c == nodo_g), fine_4_coarse));
    
    % --- CORRECCIÓN Q1: EVITAR EL DESFASE ---
    if ~isempty(vecindad)
        verH_all = [];
        for idx = vecindad(:)', verH_all = [verH_all, fine_4_coarse{idx}(:)']; end
        verH_all = unique(verH_all);
        
        S_loc = S(verH_all, verH_all);
        M_loc = M(verH_all, verH_all);
        
        try
            [Vloc_raw, Dloc] = eigs(S_loc, M_loc, k, 'smallestabs');
            [~, order] = sort(diag(Dloc), 'ascend');
            Vloc = Vloc_raw(:, order(1:min(k, size(Vloc_raw,2))));
            
            % Insertar en el bloque correspondiente
            for i = 1:size(Vloc, 2)
                v_glob = zeros(numVertices, 1);
                v_glob(verH_all) = Vloc(:,i);
                
                % Normalización y localización
                normL2 = sqrt(v_glob' * M * v_glob);
                if normL2 > 1e-12, v_glob = v_glob / normL2; end
                
                % SE GUARDA EN LA POSICIÓN EXACTA DEL BLOQUE
                eigF_total(:, (Hx-1)*k + i) = v_glob .* pu_col;
            end
        catch
            % Si falla el autoproblema, el bloque se queda en cero
            % pero NO nos saltamos el índice.
        end
    end
end

% 2. Sincronizar con nodos libres
freeNodes = setdiff(1:numVertices, idx_in);
eigF = eigF_total(freeNodes, :); 
end