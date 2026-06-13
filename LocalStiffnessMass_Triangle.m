function [St, Mt] = LocalStiffnessMass_Triangle(X)
% LocalStiffnessMass_Triangle
% Calcula matriz de rigidez (St) y masa consistente (Mt) para un triángulo lineal P1
% X : 3x2 matrix con coordenadas de los 3 vértices [x1 y1; x2 y2; x3 y3]

    % Vectores de los lados
    v1 = X(2,:) - X(1,:);
    v2 = X(3,:) - X(1,:);

    % Área del triángulo (con signo para detectar orientación)
    area2 = v1(1)*v2(2) - v1(2)*v2(1);   % área * 2
    area  = 0.5 * abs(area2);

    % Protección contra triángulos degenerados
    if area < 1e-14
        St = zeros(3,3);
        Mt = zeros(3,3);
        return;
    end

    % ================================================
    % Gradientes de las funciones de forma φ1, φ2, φ3
    % Son CONSTANTES dentro del triángulo P1
    % ================================================
    inv2A = 1 / area2;   % 1/(2*area) con signo

    grad1 = [X(3,2) - X(2,2); X(2,1) - X(3,1)] * inv2A;
    grad2 = [X(1,2) - X(3,2); X(3,1) - X(1,1)] * inv2A;
    grad3 = [X(2,2) - X(1,2); X(1,1) - X(2,1)] * inv2A;

    % Matriz de gradientes (2 filas x 3 columnas)
    Grad = [grad1, grad2, grad3];

    % ================================================
    % Matriz de rigidez local: St_ij = ∫ ∇φi · ∇φj dx = area * (∇φi · ∇φj)
    % ================================================
    St = area * (Grad' * Grad);     % Grad' * Grad = matriz 3x3 de productos escalares

    % ================================================
    % Matriz de masa consistente (exacta para P1)
    % ================================================
    Mt = (area / 3) * eye(3);

end