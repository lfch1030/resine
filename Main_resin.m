close all;
clear;
clc;

TypeM1=4;       %Type of medium associated
exponent=8;
mu=10^(exponent);

%Seleccionar tipo de problema
%type_problem='Linear';
type_problem='Semilinear';

%___Escoger malla fina___
%mesh_type='triangulos.mat';
mesh_type='Square_mesh_unif';
%mesh_type='D_LM_In_Cuadrado_Unitario_MallasMixtas_TrianleSquareVoro_MuVe.mat';
%mesh_type='meshhex.mat';
%mesh_type='mboffi.mat';
%mesh_type='voronoi_meshes.mat';
%mesh_type='CuVoronoi_1iter.mat';
%mesh_type='D_LM_In_Cuadrado_Unitario_MallasMixtas_TrianleSquareVoro_MuVe.mat';
%mesh_type='DMCuadradoUnitario_MallasMixtas_SquareVoro_MuVe.mat';
load(mesh_type)
%mesh32=meshhex32;mesh8=meshhex8;mesh64=meshhex64;mesh128=meshhex128;mesh4=meshhex4;
%mesh64=meshboffi64; mesh8=meshboffi8;  mesh16=meshboffi16; mesh32=meshboffi32; mesh4=meshboffi4;

%% ==================== ESTUDIO DE CONVERGENCIA DE MALLA ====================
% mallas_disponibles = {mesh32, mesh64, mesh128,mesh256};
% resoluciones = [32, 64, 128,256];
% resultados_p = cell(1, 3); % Para guardar los vectores de presión

%for m1 = 1:length(mallas_disponibles)




%mesh_f=mallas_disponibles{m1};
mesh_f=mesh64;
%___Escoger malla gruesa___
%mesh_type='triangulos.mat';
%mesh_type='Square_mesh_unif';
%mesh_type='D_LM_In_Cuadrado_Unitario_MallasMixtas_TrianleSquareVoro_MuVe.mat';
%mesh_type='meshhex.mat';
%mesh_type='mboffi.mat';
%mesh_type='voronoi_meshes.mat';
%mesh_type='CuVoronoi_1iter.mat';
%mesh_type='D_LM_In_Cuadrado_Unitario_MallasMixtas_TrianleSquareVoro_MuVe.mat';
%mesh_type='DMCuadradoUnitario_MallasMixtas_SquareVoro_MuVe.mat';
load(mesh_type)
%mesh32=meshboffi64; mesh8=meshboffi8;
%mesh32=meshhex32;mesh8=meshhex8;mesh64=meshhex64;mesh128=meshhex128;
mesh_c=mesh8;


switch TypeM1
    case 1
        Medium='Bars';
        new_medium_bars;
        %newperm3; % newperm2
        k1perm=fliplr(k); % newperm2 k1perm=k'
        Contrast=max(max(k1perm))/min(min(k1perm));
        Fun1=@(u) -u.*(1-u).*(1+u);    %Source
        u0=@(x,y) x.*(1-x).*y.*(1-y); %Inicial condition


    case 2
        Medium='Exact';
        Contrast=1;
        new_medium_bars;
        %newperm3; % newperm2
        k1perm=fliplr(k)*0+1;
        Fun1=@(u) (5*pi^2-1)*u;                %Source
        u0=@(x,y) sin(2*pi*x).*sin(pi*y);      %Inicial_condition
        solExact=@(t,x,y) exp(-t).*sin(2*pi*x).*sin(pi*y);

    case 3
        Medium='Fractal';
        new_medium_frac;
        %newperm3; % newperm2
        k1perm=fliplr(k); % newperm2 k1perm=k'
        Contrast=max(max(k1perm))/min(min(k1perm));
        Fun1=@(u) -u.*(1-u).*(1+u);    %Source
        u0=@(x,y) x.*(1-x).*y.*(1-y); %Inicial condition
    case 4
        Medium='Kxx_481';
        A= importdata('Kxx_48.dat');
        J1=A;
        J1=((J1-min(min(J1)))/(max(max(J1))-min(min(J1))));
        J2=J1;
        J2(:,101:end) = []; %Quita ultima columna
        J3=J1(:,101:200);
        J1=J1';

        k1perm=[J2;J3]; % newperm2 k1perm=k'
        k1perm(101:end,:)=[];
        k1perm=k1perm;
       
        mask = (k1perm > 0.001);
        k1perm(mask)  = mu;  % Valores mayores a 1.2
        k1perm(~mask) = 1;  % Todos los demás valores (restante)
        k1perm(1:10,:)=1;
        k1perm(91:100,:)=1;
        k1perm(:,1:10)=1;
        k1perm(:,91:100)=1;
        k1perm=5./k1perm;



    case 5 %Resina
        Medium='Resin1';
        newperm1

        k1perm=1./k;
        k1perm=k1perm*5;


end

% imagesc(k1perm);
% colorbar;          % Imprescindible para ver la escala de valores
% axis image;        % Garantiza que el dominio se vea cuadrado y no deformado
% colormap(jet);     % 'jet' o 'hot' funcionan bien para contrastes altos
% title('Distribución de Permeabilidad \kappa');

Contrast=max(max(k1perm))/min(min(k1perm));
% Calcula los límites reales de tu malla
xmin = min(mesh_f.V(:,1)); xmax = max(mesh_f.V(:,1));
ymin = min(mesh_f.V(:,2)); ymax = max(mesh_f.V(:,2));

x=mesh_f.V(:,1); y=mesh_f.V(:,2);

domain_box = [xmin, xmax, ymin, ymax];




% Configura el formato para mostrar más cifras significativas
format long;

% Calcula las matrices globales (de rigidez y de masa)

[A,M,F] = GlobalMatrices(mesh_f,k1perm);

M_out=AssembleBoundaryMass(mesh_f, 1, xmax);


lam1 = 0.5;
lam2 = 0.8;   % reducir lam2 para mejorar contracción
w1   = 2;
w2   = 1;
deltat=0.01;

[AnK,MnK,F] = GlobalMatrices(mesh_f,k1perm*0+1);

Lf=deltat*A+w2*M+deltat*w1*M_out;
tic;
[eigF,freeNodes,k]=eigenFun_v2(Lf,M,mesh_f,mesh_c);
time_off=toc;


boundaryVertices = unique(mesh_f.B(:));
numVertices      = size(mesh_f.V, 1);
%freeNodes        = setdiff(1:numVertices, boundaryVertices);


%function PlotEigenfunction1(uu,mesh,n4N,i,j)
% n4N es el número de eigenvectores por vecindad gruesa
% i es el i-ésimo eigenvector a graficar.
% j, es la j-ésima vecindad gruesa, de izq a der, de abajo hacia arriba.
%PlotEigenfunction1(eigF,mesh_f,k,1,1)


%iteration_methods
i_m_v2
%end

% %% ==================== ANÁLISIS DE ERROR RELATIVO ====================
% p_ref = resultados_p{4};
% V_ref = mesh256.V;
% norm_ref = norm(p_ref);
%
% % --- 2. Interpolación y Cálculo de Errores Relativos ---
% % Error Malla 32 vs 256
% F32 = scatteredInterpolant(mesh32.V(:,1), mesh32.V(:,2), resultados_p{1}, 'linear');
% err32 = norm(p_ref - F32(V_ref(:,1), V_ref(:,2))) / norm_ref;
%
% % Error Malla 64 vs 256
% F64 = scatteredInterpolant(mesh64.V(:,1), mesh64.V(:,2), resultados_p{2}, 'linear');
% err64 = norm(p_ref - F64(V_ref(:,1), V_ref(:,2))) / norm_ref;
%
% % Error Malla 128 vs 256
% F128 = scatteredInterpolant(mesh128.V(:,1), mesh128.V(:,2), resultados_p{3}, 'linear');
% err128 = norm(p_ref - F128(V_ref(:,1), V_ref(:,2))) / norm_ref;
%
% % --- 3. Reporte de Resultados ---
% fprintf('\n================ RESUMEN DE ERRORES (Ref: 256) ================ \n');
% fprintf('Error L2 (32  vs 256): %.4e\n', err32);
% fprintf('Error L2 (64  vs 256): %.4e\n', err64);
% fprintf('Error L2 (128 vs 256): %.4e\n', err128);
%
% % --- 4. Cálculo de Tasas de Convergencia ---
% r1 = log(err32/err64) / log(2);
% r2 = log(err64/err128) / log(2);
% fprintf('\nTASAS DE CONVERGENCIA ESTIMADAS:\n');
% fprintf('Orden p (32->64):   %.2f\n', r1);
% fprintf('Orden p (64->128):  %.2f\n', r2);
%
% %% ==================== GENERACIÓN DE GRÁFICA LOG-LOG ====================
% h = [1/32, 1/64, 1/128];
% errores_calc = [err32, err64, err128]; % Usamos los calculados arriba
%
% figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 750, 550]);
%
% % Graficar Error Experimental
% loglog(h, errores_calc, 's-', 'LineWidth', 2.5, 'MarkerSize', 10, ...
%     'MarkerFaceColor', '#0072BD', 'DisplayName', 'Experimental Error');
% hold on;
%
% % --- Línea de Referencia (Orden 1) ---
% C = errores_calc(1) / h(1);
% loglog(h, C * h, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Theoretical Order 1');
%
% % --- Ajustes de Estética (Journal Style) ---
% % --- 4. Ajustes de Estética (Idéntico a tu imagen) ---
% grid on;
% set(gca, 'XDir', 'reverse'); % Mantiene la coherencia: h disminuye a la derecha
% set(gca, 'FontSize', 12, 'LineWidth', 1.1, 'TickDir', 'in');
% set(gca, 'XMinorGrid', 'off', 'YMinorGrid', 'on', 'GridAlpha', 0.15);
%
% % Etiquetas (Labels)
% xlabel('Mesh size (h)', 'FontSize', 14, 'FontWeight', 'bold');
% ylabel('Relative L^2 Error', 'FontSize', 14, 'FontWeight', 'bold');
% title('Convergence Analysis - Dam Problem with Obstacle', 'FontSize', 15);
%
% % CORRECCIÓN AQUÍ:
% xticks(sort(h)); % Ordena de menor a mayor para evitar el error
% xticklabels({'1/128', '1/64', '1/32'}); % Asegura que el orden de los labels coincida con los ticks