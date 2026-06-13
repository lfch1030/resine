function [Sl, Ml, LagrangeH1Local, fl] = LocalMatrices_k1perm(X, kappa_elem, domain_box)
% kappa_elem: Ahora es el valor ESCALAR de permeabilidad para ESTE elemento.

num_nodes = 4;
Sl = zeros(num_nodes);
Ml = zeros(num_nodes);
fl = zeros(num_nodes, 1);
LagrangeH1Local = zeros(num_nodes, 1);

gauss_pts = [-1/sqrt(3), 1/sqrt(3)];
gauss_w   = [1, 1];

for i = 1:2
    for j = 1:2
        xi = gauss_pts(i); eta = gauss_pts(j);
        wi = gauss_w(i);   wj = gauss_w(j);
        
        N = 0.25 * [(1-xi)*(1-eta); (1+xi)*(1-eta); (1+xi)*(1+eta); (1-xi)*(1+eta)];
        dN_dxi  = 0.25 * [-(1-eta),  (1-eta), (1+eta), -(1+eta)];
        dN_deta = 0.25 * [-(1-xi),  -(1+xi),  (1+xi),   (1-xi)];
        
        J = [dN_dxi; dN_deta] * X; 
        detJ = det(J);
        weight = detJ * wi * wj;
        
        invJ = inv(J);
        dN_dx_dy = invJ * [dN_dxi; dN_deta];
        
        % --- Rigor Q1: Consistencia de Coeficientes ---
        % Ambos operadores deben escalar con la permeabilidad local
        Sl = Sl + kappa_elem * (dN_dx_dy' * dN_dx_dy) * weight;
        
        % OJO: Multiplicar Ml por kappa_elem es opcional según el modelo, 
        % pero para el Dam Problem con sólido, DEBE ser consistente:
        Ml = Ml + kappa_elem * (N * N') * weight; 
        
        % Vector de carga y Lagrange
        % --- En LocalMatrices_k1perm ---
xq = N' * X; % Esto es un vector 1x2 [x, y]
f_val = loadcal(xq); % Pasar el vector completo, no dos escalares
        
        fl = fl + (f_val * weight) * N;
        % Lagrange también debe escalar con kappa para la frontera libre
        LagrangeH1Local = LagrangeH1Local + (kappa_elem * weight) * N;
    end
end
end