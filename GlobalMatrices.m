function [S, M, F] = GlobalMatrices(mesh, k1perm)
% GlobalMatrices
% Ensambla la matriz de rigidez S, masa M y vector de carga F
% para elementos finitos P1 sobre una malla de polígonos.
%
% S : Matriz de rigidez  →  ∫ k(x) ∇u · ∇v dx     (incluye permeabilidad)
% M : Matriz de masa     →  ∫ u v dx              (sin k, a menos que se requiera)
% F : Vector de carga    →  ∫ f v dx

    NumberOfPolygons = size(mesh.P, 1);
    NumNodes = size(mesh.V, 1);

    % Preasignación
    S = sparse(NumNodes, NumNodes);
    M = sparse(NumNodes, NumNodes);
    F = zeros(NumNodes, 1);

    % Caja del dominio (para mapear k1perm)
    xmin = min(mesh.V(:,1));  xmax = max(mesh.V(:,1));
    ymin = min(mesh.V(:,2));  ymax = max(mesh.V(:,2));
    domain_box = [xmin, xmax, ymin, ymax];

    for k = 1:NumberOfPolygons
        m = mesh.P(k, 1);                    % número de lados/vértices del polígono
        vertvec = mesh.P(k, 2:m+1);          % índices globales de los vértices
        X = mesh.V(vertvec, 1:2);

        % Triangulación en abanico desde el primer vértice
        for i = 2:m-1
            tri_idx_local = [1, i, i+1];
            Xtri = X(tri_idx_local, :);
            glob_idx = vertvec(tri_idx_local);

            % === Matrices locales elementales ===
            [St, Mt] = LocalStiffnessMass_Triangle(Xtri);

            % Evaluación del coeficiente k(x) en el centroide
            centroid_tri = mean(Xtri, 1);
            kappa_tri = getKappaAtPoint(centroid_tri, k1perm, domain_box);

            % === Aplicación del coeficiente de permeabilidad ===
            St = kappa_tri * St;        % Rigidez SI incluye k(x)

            % Masa: Normalmente NO incluye k(x). 
            % Descomenta la línea siguiente SOLO si tu ecuación tiene término k*u
            % Mt = kappa_tri * Mt;

            % Vector de carga local (normalmente sin k)
            fl_tri = LocalLoad_Triangle(Xtri);

            % === Ensamblaje global ===
            S(glob_idx, glob_idx) = S(glob_idx, glob_idx) + St;
            M(glob_idx, glob_idx) = M(glob_idx, glob_idx) + Mt;
            F(glob_idx)           = F(glob_idx)           + fl_tri;
        end
    end

    fprintf('GlobalMatrices: Ensambladas S (%dx%d), M (%dx%d), F (%d)\n', ...
            size(S,1), size(S,2), size(M,1), size(M,2), length(F));
end