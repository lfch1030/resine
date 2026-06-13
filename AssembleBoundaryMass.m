function M_out = AssembleBoundaryMass(mesh, side_coord, axis)
    % axis: 1 para x (vertical), 2 para y (horizontal)
    num_nodes = size(mesh.V, 1);
    coords = mesh.V(:, axis);
    
    % 1. Identificación robusta de nodos en la frontera
    % Usamos una tolerancia basada en el rango de coordenadas
    tol = 1e-5 * (max(coords) - min(coords));
    nodes_on_gamma = find(abs(coords - side_coord) < tol);
    
    if isempty(nodes_on_gamma)
        error('No se encontraron nodos en la coordenada especificada.');
    end
    
    % 2. Filtrado de aristas: una arista está en Gamma si AMBOS nodos lo están
    % Usamos ismember para eficiencia en mallas grandes
    nodes_edge = mesh.E(:, 1:2);
    is_gamma = all(ismember(nodes_edge, nodes_on_gamma), 2);
    gamma_edges = nodes_edge(is_gamma, :);
    
    num_gamma_edges = size(gamma_edges, 1);
    if num_gamma_edges == 0
        error('No se encontraron aristas conectando los nodos de la frontera.');
    end

    % 3. Ensamble de matriz de masa 1D (Lineal)
    I = zeros(num_gamma_edges * 4, 1); 
    J = zeros(num_gamma_edges * 4, 1); 
    V = zeros(num_gamma_edges * 4, 1);
    ptr = 0;

    for e = 1:num_gamma_edges
        nodes = gamma_edges(e, :);
        p1 = mesh.V(nodes(1), :);
        p2 = mesh.V(nodes(2), :);
        
        Le = norm(p1 - p2); % Longitud real del segmento
        
        
        Me_local = (Le/2) * eye(2);
        
        [idxJ, idxI] = meshgrid(nodes, nodes);
        range = ptr + (1:4);
        I(range) = idxI(:); 
        J(range) = idxJ(:); 
        V(range) = Me_local(:);
        ptr = ptr + 4;
    end
    
    M_out = sparse(I(1:ptr), J(1:ptr), V(1:ptr), num_nodes, num_nodes);
end