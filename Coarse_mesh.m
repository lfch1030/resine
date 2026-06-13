

function [fine_4_coarse, coarse_nodes, fine_elements, conteo_vertices] = Coarse_mesh(mesh_f, mesh_c)
% COARSE_MESH  Construye la correspondencia entre malla fina y gruesa
%   [fine_4_coarse, coarse_nodes, fine_elements] = Coarse_mesh(mesh_f, mesh_c)
%
%   Entradas:
%       mesh_f - estructura de malla fina (campos: V, P)
%       mesh_c - estructura de malla gruesa (campos: V, P)
%
%   Salidas:
%       fine_4_coarse {Npc x 1}  - cell con índices de nodos finos por elemento grueso
%       coarse_nodes              - índices (en mesh_f.V) de nodos que definen la malla gruesa
%       fine_elements {Npc x 1}   - cell con índices de elementos finos por elemento grueso

% --- Dimensiones básicas -----------------------------------------------
Npf = size(mesh_f.P, 1);   % número de polígonos finos
Nvf = size(mesh_f.V, 1);   % número de vértices finos
Npc = size(mesh_c.P, 1);   % número de polígonos gruesos

% --- 1. Calcular centroides de todos los elementos finos ----------------
centroides_finos = zeros(Npf, 2);
for i = 1:Npf
    n_lados = mesh_f.P(i, 1);
    idx     = mesh_f.P(i, 2 : n_lados+1);
    coords  = mesh_f.V(idx, :);
    centroides_finos(i,:) = mean(coords, 1);
end

% % --- 2. Asignar cada elemento fino a su elemento grueso (usando inpolygon) ---
% fine_elements = cell(Npc, 1);
% for j = 1:Npc
%     n_lados = mesh_c.P(j, 1);
%     idx_c   = mesh_c.P(j, 2 : n_lados+1);
%     coords_c = mesh_c.V(idx_c, :);
% 
%     xv = coords_c(:,1);
%     yv = coords_c(:,2);
% 
%     % inpolygon asume polígonos posiblemente no convexos, pero funciona mejor si son convexos
%     in = inpolygon(centroides_finos(:,1), centroides_finos(:,2), xv, yv);
%     fine_elements{j} = find(in);
% end
% 
% % Check opcional: todos los elementos finos deben estar asignados
% total_asignados = sum(cellfun(@numel, fine_elements));
% if total_asignados < Npf
%     warning('Algunos elementos finos no fueron asignados a ningún grueso (%d de %d)', ...
%             Npf - total_asignados, Npf);
% end

% --- 2. Asignación EXCLUSIVA de elementos finos a elementos gruesos ---
assigned_coarse = zeros(Npf, 1);

% (respaldo) centroides gruesos
centroides_gruesos = zeros(Npc,2);
for j = 1:Npc
    n_lados = mesh_c.P(j,1);
    idx_c   = mesh_c.P(j,2:n_lados+1);
    coords_c = mesh_c.V(idx_c,:);
    centroides_gruesos(j,:) = mean(coords_c,1);
end

for j = 1:Npc
    n_lados  = mesh_c.P(j, 1);
    idx_c    = mesh_c.P(j, 2:n_lados+1);
    coords_c = mesh_c.V(idx_c, :);
    xv = coords_c(:,1);
    yv = coords_c(:,2);

    [in,on] = inpolygon(centroides_finos(:,1), centroides_finos(:,2), xv, yv);

    % Asignar solo los que aún no han sido asignados
    valid = find((in | on) & (assigned_coarse == 0));
    assigned_coarse(valid) = j;
end

% Respaldo: si quedó alguno sin asignar, asignarlo al grueso más cercano (centroide)
unassigned = find(assigned_coarse == 0);
for t = 1:numel(unassigned)
    i = unassigned(t);
    d2 = sum((centroides_gruesos - centroides_finos(i,:)).^2, 2);
    [~, jmin] = min(d2);
    assigned_coarse(i) = jmin;
end

% Construir fine_elements desde assigned_coarse
fine_elements = cell(Npc, 1);
for j = 1:Npc
    fine_elements{j} = find(assigned_coarse == j);
end

% --- 3. Obtener nodos finos únicos por cada región gruesa ----------------
fine_4_coarse = cell(Npc, 1);
for j = 1:Npc
    idx_elem = fine_elements{j};
    if isempty(idx_elem)
        fine_4_coarse{j} = [];
        continue;
    end
    
    % Recolectar todos los vértices de los elementos finos asignados
    nodos_j = [];
    for k = 1:numel(idx_elem)
        i = idx_elem(k);
        n_lados = mesh_f.P(i, 1);
        nodos_i = mesh_f.P(i, 2 : n_lados+1);
        nodos_j = [nodos_j, nodos_i];
    end
    
    fine_4_coarse{j} = unique(nodos_j);
end

% --- 4. Contar en cuántas regiones gruesas aparece cada nodo fino -------
conteo_vertices = zeros(Nvf, 1);
for c = 1:Npc
    nodos = fine_4_coarse{c};
    if ~isempty(nodos)
        conteo_vertices(nodos) = conteo_vertices(nodos) + 1;
    end
end

% --- 5. Seleccionar nodos gruesos (los que aparecen en varias regiones) ---
% Criterio típico en mallas 2D: vértices gruesos suelen compartirse por ≥ 3 regiones
% Bordes por 2, nodos internos por 1
min_compartidos = 3;               % puedes bajarlo a 2 si quieres incluir bordes
max_compartidos = max(conteo_vertices);

if max_compartidos < min_compartidos
    warning('No se encontraron nodos compartidos por ≥ %d regiones. Usando ≥ 2.', min_compartidos);
    min_compartidos = 2;
end

boundaryVertices = unique(mesh_f.B(:));
n_vertices = size(mesh_f.V, 1);

is_boundary = false(n_vertices, 1);
is_boundary(boundaryVertices) = true;

coarse_nodes = find( conteo_vertices >= 3 | (conteo_vertices == 2 & is_boundary) );

%coarse_nodes = find(conteo_vertices >= min_compartidos);

% Opcional: ordenar por número de apariciones (de mayor a menor)
[~, orden] = sort(conteo_vertices(coarse_nodes), 'descend');
coarse_nodes = coarse_nodes(orden);

% --- 6. Visualización (debug) -------------------------------------------
labels = zeros(Npf, 1);
for j = 1:Npc
    if ~isempty(fine_elements{j})
        labels(fine_elements{j}) = j;
    end
end

% --- CHECK: cada polígono fino debe pertenecer a exactamente 1 región gruesa ---
appears = zeros(Npf,1);
for j = 1:Npc
    appears(fine_elements{j}) = appears(fine_elements{j}) + 1;
end

fprintf('Fine elements: unassigned=%d, multi-assigned=%d, maxAppear=%d\n', ...
        nnz(appears==0), nnz(appears>1), max(appears));

meshplotcoarse(mesh_f, labels, coarse_nodes);



end