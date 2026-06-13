

function [S, M, Multip_LagrH1, F] = GlobalMatrices_k1(mesh, k1perm)
% Calcular número de polígonos y puntos
NumberOfPolygons = size(mesh.P, 1);
NumNodes = size(mesh.V, 1);

% 1. Calcular Bounding Box del dominio (para el mapeo de kappa)
xmin = min(mesh.V(:,1)); xmax = max(mesh.V(:,1));
ymin = min(mesh.V(:,2)); ymax = max(mesh.V(:,2));
domain_box = [xmin, xmax, ymin, ymax];

% 2. Pre-reservar memoria para el método de tripletas (Mucho más rápido)
% Estimamos un promedio de 5 vértices por polígono (5*5 = 25 entradas por elemento)
% Si hay más, los arrays crecerán dinámicamente, pero esto reduce el impacto inicial.
est_nz = NumberOfPolygons * 25; 

I_S = zeros(est_nz, 1); 
J_S = zeros(est_nz, 1); 
V_S = zeros(est_nz, 1);

I_M = zeros(est_nz, 1); 
J_M = zeros(est_nz, 1); 
V_M = zeros(est_nz, 1);

I_F = zeros(NumberOfPolygons * 5, 1); % Para el vector de carga
V_F = zeros(NumberOfPolygons * 5, 1);

I_L = zeros(NumberOfPolygons * 5, 1); % Para el multiplicador
V_L = zeros(NumberOfPolygons * 5, 1);

counter_mat = 0; % Contador para matrices
counter_vec = 0; % Contador para vectores

% 3. Bucle sobre elementos
for k = 1:NumberOfPolygons
    m = mesh.P(k, 1);               % número de vértices
    vertvec = mesh.P(k, 2:m+1);     % índices globales
    X = mesh.V(vertvec, 1:2);       % coordenadas
    
    % Llamada a la función local corregida (pasando domain_box)
    [Sl, Ml, LagrangeH1Local, fl] = LocalMatrices_k1perm(X, k1perm, domain_box);
    
    % --- Preparar ensamblaje usando Tripletas ---
    
    % Crear grid de índices locales (todas las combinaciones i,j del elemento)
    [J_local, I_local] = meshgrid(vertvec, vertvec);
    
    num_entries = m^2; % Cantidad de entradas en la matriz local
    
    % Verificar si necesitamos ampliar los arrays (por seguridad)
    if (counter_mat + num_entries) > length(I_S)
        increment = est_nz; % Duplicar o añadir bloque
        I_S = [I_S; zeros(increment,1)]; J_S = [J_S; zeros(increment,1)];
        V_S = [V_S; zeros(increment,1)]; 
        I_M = [I_M; zeros(increment,1)]; J_M = [J_M; zeros(increment,1)];
        V_M = [V_M; zeros(increment,1)];
    end
    
    % Llenar tripletas para Rigidez (S) y Masa (M)
    range_mat = counter_mat + (1:num_entries);
    I_S(range_mat) = I_local(:);
    J_S(range_mat) = J_local(:);
    V_S(range_mat) = Sl(:);
    
    % Nota: Usamos los mismos índices I, J para Masa porque tienen la misma estructura
    I_M(range_mat) = I_local(:);
    J_M(range_mat) = J_local(:);
    V_M(range_mat) = Ml(:);
    
    counter_mat = counter_mat + num_entries;
    
    % Llenar tripletas para Vectores (F y Multiplicador)
    if (counter_vec + m) > length(I_F)
         I_F = [I_F; zeros(NumberOfPolygons*5, 1)];
         V_F = [V_F; zeros(NumberOfPolygons*5, 1)];
         I_L = [I_L; zeros(NumberOfPolygons*5, 1)];
         V_L = [V_L; zeros(NumberOfPolygons*5, 1)];
    end
    
    range_vec = counter_vec + (1:m);
    
    I_F(range_vec) = vertvec(:); % Indices globales (fila)
    V_F(range_vec) = fl(:);      % Valores
    
    I_L(range_vec) = vertvec(:);
    V_L(range_vec) = LagrangeH1Local(:);
    
    counter_vec = counter_vec + m;
end

% 4. Recortar ceros sobrantes
I_S = I_S(1:counter_mat); J_S = J_S(1:counter_mat); V_S = V_S(1:counter_mat);
I_M = I_M(1:counter_mat); J_M = J_M(1:counter_mat); V_M = V_M(1:counter_mat);

I_F = I_F(1:counter_vec); V_F = V_F(1:counter_vec);
I_L = I_L(1:counter_vec); V_L = V_L(1:counter_vec);

% 5. Crear matrices Sparse finales (Aquí se suman las contribuciones repetidas)
S = sparse(I_S, J_S, V_S, NumNodes, NumNodes);
M = sparse(I_M, J_M, V_M, NumNodes, NumNodes);

% Para vectores, sparse acumula valores con el mismo índice automáticamente
F_sparse = sparse(I_F, ones(length(I_F),1), V_F, NumNodes, 1);
F = full(F_sparse); % Convertir a full si prefieres vector columna denso

Multip_Lagr_sparse = sparse(I_L, ones(length(I_L),1), V_L, NumNodes, 1);
Multip_LagrH1 = full(Multip_Lagr_sparse);

end