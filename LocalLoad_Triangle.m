function fl = LocalLoad_Triangle(X)
% Calcula el vector de carga local para un triángulo usando loadcal
% Integra usando cuadratura de 3 puntos (centroid + vértices ponderados) 
% o aproximación simple. Suficiente para la fuente polinómica que tienes.

    % Opción eficiente: regla de cuadratura de 1 punto (centroide) * área * 3
    % (exacta si loadcal fuera constante, buena aproximación para tu caso)
    
    centroid = mean(X, 1);
    f_centroid = loadcal(centroid);
    area = polyarea(X(:,1), X(:,2));   % área del triángulo
    
    % Distribución uniforme a los 3 nodos (lumped)
    fl = (area * f_centroid / 3) * ones(3, 1);
    
    % Alternativa más precisa (masa consistente con loadcal):
    % fl = LocalStiffnessMass_Triangle(X) * [f1; f2; f3] pero con f evaluada en nodos
    % f_nodes = [loadcal(X(1,:)); loadcal(X(2,:)); loadcal(X(3,:))];
    % Mt = LocalStiffnessMass_Triangle(X);  % reutilizamos Mt
    % fl = Mt * f_nodes;   % <-- descomenta si quieres versión consistente
end