function PlotSolution_sat(uu, mesh_f, mesh_c, n_fig, name, Medium, Contrast, add, T, type_problem, N_steps, mesh_type)
    % Suponemos que uu es vector columna por nodo (solución escalar o 1ª componente)

    % 1. Preparación de la conectividad con NaN como separador
    P = mesh_f.P(:, 2:end);           % quitamos la columna de #nodos si existe
    if min(P(:)) == 0
        P = P + 1;                    % corregir indexado desde 0 si aplica
    end
    
    % Crear matriz de caras con NaN donde termina cada polígono
    maxVerts = max(mesh_f.P(:,1));    % máximo número de vértices por elemento
    nElems   = size(mesh_f.P, 1);
    
    faces = NaN(nElems, maxVerts);
    for ie = 1:nElems
        nv = mesh_f.P(ie,1);
        faces(ie, 1:nv) = mesh_f.P(ie, 2:(nv+1));
    end

    % 2. Figura
    figure(n_fig); clf; hold off;

    patch('Faces',       faces, ...
          'Vertices',    mesh_f.V, ...
          'FaceVertexCData', uu, ...
          'FaceColor',   'interp', ...
          'EdgeColor',   [0.2 0.2 0.2], ...
          'LineWidth',   0.12, ...
          'EdgeAlpha',   0.35);

    % 3. Configuración básica
    title(name, 'Interpreter', 'latex', 'FontSize', 24);
    view(2);
    axis tight equal;
    colormap(parula(256));         % menos colores → PDF más ligero
    colorbar('TickLabelInterpreter', 'latex');
    set(gca, 'TickLabelInterpreter', 'latex');



set(gca, 'Position', get(gca, 'OuterPosition') - ...
    get(gca, 'TightInset') * [-1 0 1 0; 0 -1 0 1; 0 0 1 0; 0 0 0 1]);

    % 4. Nombre de archivo (tu lógica mejorada y más segura)
    base_name = sprintf('%s_Sol_%s_Med_%s_Cont_%g_Nvf_%g_Nvc_%g_T_%g_nt_%d_%s', ...
        replace(name, {' ', '$', '{', '}', '^', '(', ')', '='}, ''), ...
        type_problem, Medium, Contrast, ...
        sqrt(size(mesh_f.P,1)), sqrt(size(mesh_c.P,1)), ...
        T, N_steps, mesh_type);

    safe_name = regexprep(base_name, '[^a-zA-Z0-9_-]', '_');
    safe_name = strrep(safe_name, '__', '_');

    % 5. Exportar (elige según necesidad)
    outdir = 'figure'; if ~exist(outdir,'dir'), mkdir(outdir); end
    filename = fullfile(outdir, [safe_name '.pdf']);

    % Opción recomendada: híbrido (rápido y buena calidad)
   exportgraphics(gcf, filename, 'ContentType', 'vector', 'BackgroundColor', 'none');
 
end