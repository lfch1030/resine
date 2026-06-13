%% ====================== VISUALIZACIÓN EVOLUCIÓN TEMPORAL ======================
% Fig 20: solución fina    — fila 1: presión, fila 2: saturación
% Fig 21: solución gruesa  — fila 1: presión, fila 2: saturación
% Un solo colorbar por fila, a la derecha de la última columna.

% --- 1. Conectividad ---
P_conn = mesh_f.P(:, 2:end);
if min(P_conn(:)) == 0, P_conn = P_conn + 1; end
maxVerts = max(mesh_f.P(:,1));
nElems   = size(mesh_f.P, 1);
faces    = NaN(nElems, maxVerts);
for ie = 1:nElems
    nv = mesh_f.P(ie,1);
    faces(ie, 1:nv) = mesh_f.P(ie, 2:(nv+1));
end

% --- 2. Parámetros ---
n_snaps  = size(snap_p_fine, 2);
fig_w    = 300 * n_snaps + 60;   % +60 para el colorbar único
fig_h    = 520;
cmap_p   = jet(128);
cmap_s   = parula(256);
clim_p   = [0, 1];
clim_s   = [0, 1];
label_fs = 13;
title_fs = 10;

outdir = 'figure';
if ~exist(outdir,'dir'), mkdir(outdir); end

% --- 3. Función interna: dibuja patch SIN colorbar ---
    function local_draw_nc(ax, faces, V, uu, cmap, clims, ttl, fs)
        axes(ax); cla;
        patch('Faces',           faces, ...
              'Vertices',        V, ...
              'FaceVertexCData', uu, ...
              'FaceColor',       'interp', ...
              'EdgeColor',       [0.2 0.2 0.2], ...
              'LineWidth',       0.12, ...
              'EdgeAlpha',       0.25);
        view(2); axis tight equal off;
        colormap(ax, cmap);
        clim(ax, clims);
        title(ax, ttl, 'Interpreter', 'latex', 'FontSize', fs);
    end

% --- 4. Función interna: añade colorbar único a la derecha de un eje ---
    function add_single_colorbar(ax_ref, cmap, clims, label, fs)
        % Obtiene posición del eje de referencia y coloca colorbar contiguo
        pos  = ax_ref.Position;           % [x y w h]
        cb_x = pos(1) + pos(3) + 0.01;  % justo a la derecha
        cb_w = 0.018;
        cb_ax = axes('Position', [cb_x, pos(2), cb_w, pos(4)]);
        colormap(cb_ax, cmap);
        cb = colorbar(cb_ax, 'Location', 'manual', ...
                      'Position', [cb_x, pos(2), cb_w, pos(4)]);
        clim(cb_ax, clims);
        cb.TickLabelInterpreter = 'latex';
        cb.FontSize = fs - 2;
        if ~isempty(label)
            cb.Label.String = label;
            cb.Label.Interpreter = 'latex';
            cb.Label.FontSize = fs - 1;
        end
        axis(cb_ax, 'off');
    end

%% --- 5. Figura malla FINA ---
figure(20); clf;
set(gcf, 'Position', [50 50 fig_w fig_h], 'Color', 'w');

ax_p = gobjects(1, n_snaps);
ax_s = gobjects(1, n_snaps);

for ic = 1:n_snaps
    t_val = snap_times(ic);

    ax_p(ic) = subplot(2, n_snaps, ic);
    local_draw_nc(ax_p(ic), faces, mesh_f.V, snap_p_fine(:,ic), ...
                  cmap_p, clim_p, sprintf('$p_h,\\;t=%.3f$', t_val), title_fs);

    ax_s(ic) = subplot(2, n_snaps, ic + n_snaps);
    local_draw_nc(ax_s(ic), faces, mesh_f.V, snap_s_fine(:,ic), ...
                  cmap_s, clim_s, sprintf('$\\theta_h,\\;t=%.3f$', t_val), title_fs);
end

% Colorbar único por fila — anclado al último eje de cada fila
add_single_colorbar(ax_p(end), cmap_p, clim_p, '$p$', label_fs);
add_single_colorbar(ax_s(end), cmap_s, clim_s, '$\theta$', label_fs);

%sgtitle('Fine-scale solution', 'Interpreter', 'latex', 'FontSize', label_fs + 2);
exportgraphics(gcf, fullfile(outdir, 'evolution_fine.pdf'), ...
    'ContentType', 'vector', 'BackgroundColor', 'none');

%% --- 6. Figura malla GRUESA ---
figure(21); clf;
set(gcf, 'Position', [50 50 fig_w fig_h], 'Color', 'w');

ax_p = gobjects(1, n_snaps);
ax_s = gobjects(1, n_snaps);

for ic = 1:n_snaps
    t_val = snap_times(ic);

    ax_p(ic) = subplot(2, n_snaps, ic);
    local_draw_nc(ax_p(ic), faces, mesh_f.V, snap_p_coarse(:,ic), ...
                  cmap_p, clim_p, ...
                  sprintf('$p_{ms}^{(%d)},\\;t=%.3f$', Neig_max, t_val), title_fs);

    ax_s(ic) = subplot(2, n_snaps, ic + n_snaps);
    local_draw_nc(ax_s(ic), faces, mesh_f.V, snap_s_coarse(:,ic), ...
                  cmap_s, clim_s, ...
                  sprintf('$\\theta_{ms}^{(%d)},\\;t=%.3f$', Neig_max, t_val), title_fs);
end

add_single_colorbar(ax_p(end), cmap_p, clim_p, '$p$', label_fs);
add_single_colorbar(ax_s(end), cmap_s, clim_s, '$\theta$', label_fs);

%sgtitle(sprintf('Multiscale solution $L_i = %d$', Neig_max), ...
%    'Interpreter', 'latex', 'FontSize', label_fs + 2);
exportgraphics(gcf, fullfile(outdir, 'evolution_coarse.pdf'), ...
    'ContentType', 'vector', 'BackgroundColor', 'none');

fprintf('Figuras exportadas en %s/\n', outdir);