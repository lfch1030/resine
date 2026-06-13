function [ux, uy, nodo_obs] = getDarcyVelocity(p_fine, mesh_f, k1perm)
% getDarcyVelocity  Calcula la velocidad de Darcy u = -kappa * grad(p)
%
% Convención de la malla (verificada):
%   - x varía más rápido en el vector p_fine: nodo i+1 tiene x distinta, misma y
%   - Nodo k*N_side+1 tiene misma x que nodo 1, y distinta → salto de fila cada N_side
%   - Por tanto: reshape(p_fine, N_side, N_side) da una matriz donde
%     la columna j corresponde a x_j y la fila i corresponde a y_i
%     es decir, P(i,j) = p(x_j, y_i)  [filas=y, columnas=x]
%
% k1perm: matriz 100x100 donde filas=y, columnas=x (mismo convenio que P)

%% 1. Dimensiones
num_nodes    = length(p_fine);
N_side       = round(sqrt(num_nodes));
N_elem       = N_side - 1;

assert(N_side^2 == num_nodes, 'La malla no es cuadrada estructurada.');

min_x = min(mesh_f.V(:,1));  max_x = max(mesh_f.V(:,1));
min_y = min(mesh_f.V(:,2));  max_y = max(mesh_f.V(:,2));
dx = (max_x - min_x) / N_elem;
dy = (max_y - min_y) / N_elem;

%% 2. Reconstrucción de la presión como matriz [y x]
% x varía más rápido → reshape llena filas → P(i,j) = p(y_i, x_j)
% reshape(p_fine, N_side, N_side) daría P donde columna = y (incorrecto)
% Necesitamos: filas = y, columnas = x
% Como x varía más rápido: los primeros N_side valores son y=0, x=0..1
% → reshape da una fila por cada y → P tiene filas en x, columnas en y
% → transponemos para tener filas=y, columnas=x
P = reshape(p_fine, N_side, N_side)';
% Ahora P(i,j): fila i = y_i (creciente), columna j = x_j (creciente)

%% 3. Gradientes en centros de elementos (N_elem x N_elem)
% dP/dx: diferencia entre columnas adyacentes (dirección x)
dpdx_faces = (P(:, 2:end) - P(:, 1:end-1)) / dx;  % N_side x N_elem
dpdx_e = 0.5 * (dpdx_faces(1:end-1, :) + dpdx_faces(2:end, :));  % N_elem x N_elem

% dP/dy: diferencia entre filas adyacentes (dirección y)
dpdy_faces = (P(2:end, :) - P(1:end-1, :)) / dy;  % N_elem x N_side
dpdy_e = 0.5 * (dpdy_faces(:, 1:end-1) + dpdy_faces(:, 2:end));  % N_elem x N_elem

%% 4. Permeabilidad en centros de elementos
% k1perm es 100x100 con filas=y, columnas=x (mismo convenio que P)
[Ny_k, Nx_k] = size(k1perm);

% Coordenadas de los centros de k1perm
x_k = linspace(min_x, max_x, Nx_k);
y_k = linspace(min_y, max_y, Ny_k);
[Xk, Yk] = meshgrid(x_k, y_k);

% Coordenadas de los centros de los elementos de la malla fina
x_e = linspace(min_x + dx/2, max_x - dx/2, N_elem);
y_e = linspace(min_y + dy/2, max_y - dy/2, N_elem);
[Xe, Ye] = meshgrid(x_e, y_e);

% Interpolación con nearest para preservar contrastes del obstáculo
K_e = interp2(Xk, Yk, k1perm, Xe, Ye, 'nearest', min(k1perm(:)));

%% 5. Velocidad de Darcy en centros de elementos
ux_e = -K_e .* dpdx_e;   % N_elem x N_elem
uy_e = -K_e .* dpdy_e;   % N_elem x N_elem

%% 6. Interpolación de permeabilidad en nodos (para máscara de obstáculo)
x_n = linspace(min_x, max_x, N_side);
y_n = linspace(min_y, max_y, N_side);
[Xn, Yn] = meshgrid(x_n, y_n);
%% 6. Interpolación de permeabilidad en nodos
K_n  = interp2(Xk, Yk, k1perm, Xn, Yn, 'nearest', min(k1perm(:)));

% CORRECCIÓN: transponer antes de vectorizar, igual que ux y uy
K_n_t    = K_n';                        % filas=x, columnas=y → x varía más rápido
nodo_obs = K_n_t(:) < 1e-3;            % máscara lógica con mismo orden que mesh_f.V
% Máscara de obstáculo en nodos (índices como vector)


%% 7. Promediado elemento → nodo (node averaging)
ux_m  = zeros(N_side, N_side);
uy_m  = zeros(N_side, N_side);
count = zeros(N_side, N_side);

for i = 0:1
    for j = 0:1
        row_idx = (1:N_elem) + i;
        col_idx = (1:N_elem) + j;
        ux_m(row_idx, col_idx) = ux_m(row_idx, col_idx) + ux_e;
        uy_m(row_idx, col_idx) = uy_m(row_idx, col_idx) + uy_e;
        count(row_idx, col_idx) = count(row_idx, col_idx) + 1;
    end
end

ux_m = ux_m ./ count;
uy_m = uy_m ./ count;

%% 8. Condición de no-penetración en paredes superior e inferior
y_tol = 1e-9;
[~, Yn_flat] = meshgrid(x_n, y_n);
wall_mask = abs(Yn_flat - min_y) < y_tol | abs(Yn_flat - max_y) < y_tol;
uy_m(wall_mask) = 0;

%% 9. Salida como vectores columna
% El orden de salida debe coincidir con el orden de los nodos en mesh_f.V
% Como x varía más rápido en mesh_f.V, transponemos antes de vectorizar:
% ux_m tiene filas=y, columnas=x → transpuesta tiene filas=x → (:) varía primero en x ✓
ux_t = ux_m';
uy_t = uy_m';
ux   = ux_t(:);
uy   = uy_t(:);

end