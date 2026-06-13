function [] = meshplotcoarse(mesh, labels,nodos_gruesos)
% Dibuja la malla poligonal coloreada por etiquetas (labels)
% y muestra el número de cada arista sobre su punto medio

figure;
clf;
hold on;
axis equal;
box on;

P = mesh.V;
E = mesh.E;
Polygons = mesh.P;

Np = size(Polygons, 1);
%cmap = lines(max(labels)); % Mapa de colores: puede usar parula, turbo, hsv, etc.

% Dibujar los polígonos con color según su etiqueta
% Dibujar los polígonos con color y número de clúster
[~, ~, label_compact] = unique(labels);  % etiquetas en 1:k consecutivas
%cmap=hsv(Np)   ;   % tantos colores como grupos únicos
cmap =colorcube(Np);  % o hsv(k), parula(k), jet(k),turbo(Np),colorcube(Np),prism(Np);
for i = 1:Np
    n_lados = Polygons(i,1);
    idx = Polygons(i,2:n_lados+1);
    coords = P(idx, :);

    col = cmap(label_compact(i), :);

    fill(coords(:,1), coords(:,2), col, ...
         'FaceAlpha', 0.5, 'EdgeColor', 'k');

    %Centroide (opcional para mostrar texto)
    c = mean(coords, 1);
     text(c(1), c(2), num2str(labels(i)), 'FontSize', 12);
end
%%Agregar texto con el número de vértice
% for i = 1:size(P,1)
%     text(P(i,1), P(i,2), num2str(i), 'FontSize', 12, ...
%          'Color', 'k', 'HorizontalAlignment', 'center', ...
%          'VerticalAlignment', 'middle');
% end
% % Dibujar y numerar las aristas
% for i = 1:size(E,1)
%     v1 = E(i,1);
%     v2 = E(i,2);
%     x = [P(v1,1), P(v2,1)];
%     y = [P(v1,2), P(v2,2)];
% 
%     % Dibuja la arista
%     plot(x, y, 'k');
% 
%     % Punto medio para colocar el número
%     xm = mean(x);
%     ym = mean(y);
%     text(xm, ym, num2str(i), ...
%         'FontSize', 8, ...
%         'Color', 'r', ...
%         'HorizontalAlignment', 'center', ...
%         'VerticalAlignment', 'middle');
% end
plot(mesh.V(nodos_gruesos,1), mesh.V(nodos_gruesos,2), 'or', 'MarkerSize', 5,LineWidth=1);
title('Coarse mesh', 'FontSize', 18);
axis off
end
