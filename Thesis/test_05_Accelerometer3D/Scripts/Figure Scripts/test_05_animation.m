%% =====================================================================
%  3D ACCELEROMETER - animations of the impact for the thesis defence
%  FOM of the two coarse-mesh cases, D (Sim 1, 1e6 g) and U (Sim 2, 3e5 g).
%  Per case, two videos (MP4, 1280 x 720, 30 fps):
%
%    full   the whole structure from above and from below (the lower stops hit
%           first and are hidden from above): skin coloured by the displacement
%           magnitude, stops in the colours of structure_3D, nodes touching the
%           wall in red and those that touched it a moment ago in orange, walls
%           as thin plates, and the distance to the wall of the node that hits
%           hardest with a cursor. Displacements amplified, walls by the same
%           factor.
%    zoom   the stop that hits hardest, close up, with its wall. The
%           displacements are NOT amplified: what is seen is the real motion.
%
%  CASES / WHICH select what is rendered; PREVIEW writes stills only.
%  Output: figures/animation/accel3D_<D|U>_<full|zoom>.mp4
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
if isempty(which('KirchoffMaterial'))
    run(fullfile(test_root, '..', '..', 'startup.m'));
end
cd(test_root);

%% --- Configuration ----------------------------------------------------
CASES   = {'D', 'U'};
WHICH   = 'all';                       % 'full' | 'zoom' | 'all'
PREVIEW = false;
cfg_case = struct('D', struct('folder', 'Campaign3D_Sim1_h025', 'label', '$10^6$ g'), ...
                  'U', struct('folder', 'Campaign3D_Sim2_h025', 'label', '$3\cdot10^5$ g'));
fom_file = 'FOMGA_Q5_K0.003125.mat';
fps = 60;
out_dir = fullfile(test_root, 'figures', 'animation');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
tabs = {'A', [0.835 0.369 0.000]; 'B', [0.902 0.624 0.000]; ...
        'C', [0.580 0.240 0.690]; 'D', [0.000 0.560 0.500]};

for ic = 1:numel(CASES)
    tag = CASES{ic};
    sd = load_case(test_root, cfg_case.(tag).folder, fom_file, tabs);
    sd.tag = tag; sd.label = cfg_case.(tag).label;
    if any(strcmp(WHICH, {'full', 'all'})), render_full(sd, out_dir, fps, PREVIEW); end
    if any(strcmp(WHICH, {'zoom', 'all'})), render_zoom(sd, out_dir, fps / 2, PREVIEW); end   % slow motion: 30 fps
end

%% =====================================================================
function sd = load_case(test_root, folder, fom_file, tabs)
    d = fullfile(test_root, 'results', 'THESIS', folder);
    Rc = load(fullfile(d, 'run_config.mat'), 'cfg', 'Interfaces');
    F  = load(fullfile(d, fom_file), 't', 'y_contact', 'u_full');
    sd.t = F.t(:)';
    S = FeStructure();
    S.mesh_file    = fullfile(test_root, 'mesh', Rc.cfg.mesh_file);
    S.element_type = Rc.cfg.element_type;
    S.E = Rc.cfg.E; S.nu = Rc.cfg.nu; S.rho = Rc.cfg.rho;
    S.set_specs = Rc.cfg.node_sets; S.bc_sets = Rc.cfg.bc_sets;
    S.build();
    sd.X = S.nodes;
    [skin, ~] = getSkin3D(S.elements); sd.skin = skin.';
    U = F.u_full;
    if size(U, 1) ~= numel(sd.X), U = S.AssemblyObj.unconstrain_vector(U); end
    sd.U = U; sd.nn = size(sd.X, 1);
    sd.labels = fieldnames(Rc.Interfaces)'; nI = numel(sd.labels);
    sd.idx = cell(1, nI); sd.pen = cell(1, nI); sd.nv = zeros(nI, 3); sd.gap = zeros(1, nI); sd.tab = strings(1, nI);
    for i = 1:nI
        I = Rc.Interfaces.(sd.labels{i});
        sd.idx{i} = I.nodes(:);
        g = I.gap_nodes(:);
        sd.pen{i} = F.y_contact.(sd.labels{i}).normal - g;          % > 0: touching
        nv = I.normal(:)'; sd.nv(i, :) = nv / norm(nv);
        sd.gap(i) = mean(g);
        sd.tab(i) = regexprep(sd.labels{i}, '^stop_([A-D])_.*$', '$1');
    end
    sd.tabs = tabs;
    pk = cellfun(@(p) max(p(:)), sd.pen); [~, sd.iw] = max(pk);
    [sd.nw, ~] = ind2sub(size(sd.pen{sd.iw}), find(sd.pen{sd.iw} == pk(sd.iw), 1));
    n_act_t = sum(cell2mat(cellfun(@(p) sum(p > 0, 1), sd.pen(:), 'UniformOutput', false)), 1);
    sd.t_first = sd.t(find(n_act_t > 0, 1));
    fprintf('%s: hardest node %s #%d, peak penetration %.1f nm; first contact at %.2f us, max %d nodes touching\n', ...
        folder, sd.labels{sd.iw}, sd.nw, 1e3 * pk(sd.iw), 1e6 * sd.t_first, max(n_act_t));
    sd.umax = 0;
    for j = round(linspace(1, numel(sd.t), 60)), sd.umax = max(sd.umax, max(vecnorm(disp_at(sd, j), 2, 2))); end
    fprintf('   max |u| = %.2f um\n', sd.umax);
end

function s = stop_name(l)
    tk = regexp(l, '^stop_([A-D])_(top|bot)$', 'tokens', 'once');
    s = sprintf('%s, %s face', tk{1}, ternary_str(strcmp(tk{2}, 'top'), 'upper', 'lower'));
end

function s = ternary_str(c, a, b)
    if c, s = a; else, s = b; end
end

function u = disp_at(sd, j)
    u = reshape(sd.U(:, j), 3, sd.nn).';
end

function fig = new_fig()
    fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [60 60 1280 720], 'Visible', 'off');
end

function axo = overlay_axes(fig)
    axo = axes(fig, 'Position', [0 0 1 1], 'Visible', 'off'); hold(axo, 'on'); xlim(axo, [0 1]); ylim(axo, [0 1]);
end

function c = tab_colour(sd, i)
    c = sd.tabs{strcmp(sd.tabs(:, 1), sd.tab(i)), 2};
end

function wall_plate(ax, Xs, nv, offset, c, scale, alpha)
% Thin translucent plate at the wall of one interface, offset by the gap.
    cen = mean(Xs, 1); dd = Xs - cen;
    [~, ~, V] = svd(dd, 'econ'); e1 = V(:, 1)'; e2 = V(:, 2)';
    s1 = scale * max(abs(dd * e1')); s2 = scale * max(abs(dd * e2'));
    p0 = cen + offset * nv;
    P = [p0 - s1 * e1 - s2 * e2; p0 + s1 * e1 - s2 * e2; p0 + s1 * e1 + s2 * e2; p0 - s1 * e1 + s2 * e2];
    patch(ax, 'Vertices', P, 'Faces', [1 2 3 4], 'FaceColor', c, 'FaceAlpha', alpha, 'EdgeColor', c, 'LineWidth', 1.0);
end

function vw = open_video(out_dir, tag, name, fps, PREVIEW)
    vw = [];
    if ~PREVIEW
        vw = VideoWriter(fullfile(out_dir, sprintf('accel3D_%s_%s.mp4', tag, name)), 'MPEG-4');
        vw.FrameRate = fps; vw.Quality = 95; open(vw);
    end
end

function write_frame(vw, fig, PREVIEW, out_dir, tag, name, k)
    if PREVIEW
        exportgraphics(fig, fullfile(out_dir, sprintf('preview_%s_%s_%02d.png', tag, name, k)), 'Resolution', 100);
    else
        writeVideo(vw, print(fig, '-RGBImage', '-r0'));
    end
end

function lights(ax)
    camlight(ax, 'headlight'); camlight(ax, 'left'); lighting(ax, 'gouraud');
end

function cm = disp_map()
% pale grey-blue (still) to deep orange-red (large displacement)
    a = [0.90 0.93 0.97; 0.62 0.78 0.90; 0.98 0.85 0.55; 0.93 0.45 0.20; 0.60 0.10 0.10];
    cm = interp1(linspace(0, 1, size(a, 1)), a, linspace(0, 1, 256));
end

function bb = deformed_box(sd, amp)
    bb = [min(sd.X); max(sd.X)];
    for j = round(linspace(1, numel(sd.t), 60))
        Xd = sd.X + amp * disp_at(sd, j); bb = [min(bb(1, :), min(Xd)); max(bb(2, :), max(Xd))];
    end
end

function recent = touched_recently(sd, j, w)
% nodes (per interface) that touched the wall in the last w samples but not now
    nI = numel(sd.labels); recent = cell(1, nI);
    for i = 1:nI
        k0 = max(1, j - w);
        recent{i} = any(sd.pen{i}(:, k0:j) > 0, 2) & ~(sd.pen{i}(:, j) > 0);
    end
end

%% ---------------------------------------------------------------------
function render_full(sd, out_dir, fps, PREVIEW)
    amp = 12; stride = 1; w_recent = 30;                       % 30 samples = 0.3 us of afterglow
    nI = numel(sd.labels); bb = deformed_box(sd, amp);
    fig = new_fig(); ax = gobjects(1, 2); S = cell(1, 2); el = [30 -30];
    for q = 1:2
        ax(q) = axes(fig, 'Position', [0.5 * (q - 1) - 0.01 * (q == 1), 0.17, 0.52, 0.72]); hold(ax(q), 'on');
        S{q}.skin = patch(ax(q), 'Faces', sd.skin, 'Vertices', sd.X, 'FaceVertexCData', zeros(sd.nn, 1), 'FaceColor', 'interp', ...
            'EdgeColor', [0.25 0.30 0.38], 'EdgeAlpha', 0.07, 'FaceLighting', 'gouraud', ...
            'AmbientStrength', 0.50, 'DiffuseStrength', 0.70, 'SpecularStrength', 0.25, 'SpecularExponent', 20);
        colormap(ax(q), disp_map()); clim(ax(q), [0 sd.umax]);
        S{q}.free = gobjects(1, nI); S{q}.hit = gobjects(1, nI); S{q}.rec = gobjects(1, nI);
        for i = 1:nI
            c = tab_colour(sd, i);
            S{q}.free(i) = plot3(ax(q), nan, nan, nan, 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'none');
            S{q}.rec(i)  = plot3(ax(q), nan, nan, nan, 'o', 'MarkerSize', 5.5, 'MarkerFaceColor', [1.00 0.62 0.15], 'MarkerEdgeColor', 'none');
            S{q}.hit(i)  = plot3(ax(q), nan, nan, nan, 'o', 'MarkerSize', 7.5, 'MarkerFaceColor', [0.85 0.08 0.08], 'MarkerEdgeColor', 'w', 'LineWidth', 0.8);
            wall_plate(ax(q), sd.X(sd.idx{i}, :), sd.nv(i, :), amp * sd.gap(i), c, 1.25, 0.28);
        end
        axis(ax(q), 'equal'); axis(ax(q), 'off'); view(ax(q), -32, el(q));
        xlim(ax(q), bb(:, 1)' + [-12 12]); ylim(ax(q), bb(:, 2)' + [-12 12]); zlim(ax(q), bb(:, 3)' + [-12 12]);
        camproj(ax(q), 'orthographic'); lights(ax(q));
    end
    % colour bar and inset
    cb = colorbar(ax(1), 'Location', 'southoutside', 'Position', [0.05 0.075 0.24 0.016], 'FontSize', 11, 'TickLabelInterpreter', 'latex');
    cb.Label.String = 'displacement magnitude [$\mu$m]'; cb.Label.Interpreter = 'latex';
    axi = axes(fig, 'Position', [0.60 0.095 0.36 0.13], 'Color', 'none'); hold(axi, 'on');
    iw = sd.iw; nw = sd.nw; tt = 1e6 * sd.t;
    plot(axi, tt, -sd.pen{iw}(nw, :), '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.3);
    hC = xline(axi, 0, '-', 'Color', [0.85 0.08 0.08], 'LineWidth', 1.6);
    set(axi, 'FontSize', 11, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
    xlabel(axi, 'time [$\mu$s]', 'Interpreter', 'latex'); xlim(axi, [0 tt(end)]);
    ylabel(axi, 'gap [$\mu$m]', 'Interpreter', 'latex');
    title(axi, sprintf('distance to the wall, stop %s', stop_name(sd.labels{iw})), 'FontSize', 11, 'FontWeight', 'normal', 'Interpreter', 'latex');
    axo = overlay_axes(fig);
    hT = text(axo, 0.02, 0.97, '', 'FontSize', 24, 'VerticalAlignment', 'top', 'Interpreter', 'latex');
    hN = text(axo, 0.02, 0.905, '', 'FontSize', 14, 'VerticalAlignment', 'top', 'Color', [0.35 0.35 0.35], 'Interpreter', 'latex');
    text(axo, 0.98, 0.97, sprintf('shock %s', sd.label), 'FontSize', 20, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Interpreter', 'latex');
    text(axo, 0.98, 0.905, 'FOM, 22\,302 DOF', 'FontSize', 14, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Color', [0.35 0.35 0.35], 'Interpreter', 'latex');
    text(axo, 0.25, 0.855, 'seen from above', 'FontSize', 14, 'HorizontalAlignment', 'center', 'Interpreter', 'latex', 'Color', [0.35 0.35 0.35]);
    text(axo, 0.75, 0.855, 'seen from below', 'FontSize', 14, 'HorizontalAlignment', 'center', 'Interpreter', 'latex', 'Color', [0.35 0.35 0.35]);
    if PREVIEW
        frames = arrayfun(@(tt) find(sd.t >= tt, 1), sd.t_first + [-0.3 0 0.3 1.5 4] * 1e-6);
    else
        frames = 1:stride:numel(sd.t);
    end
    vw = open_video(out_dir, sd.tag, 'full', fps, PREVIEW);
    for k = 1:numel(frames)
        j = frames(k); u = disp_at(sd, j); rec = touched_recently(sd, j, w_recent);
        for q = 1:2
            set(S{q}.skin, 'Vertices', sd.X + amp * u, 'FaceVertexCData', vecnorm(u, 2, 2));
            for i = 1:nI
                a = sd.pen{i}(:, j) > 0; r = rec{i}; f = ~a & ~r;
                xd = sd.X(sd.idx{i}, :) + amp * u(sd.idx{i}, :);
                set(S{q}.free(i), 'XData', xd(f, 1), 'YData', xd(f, 2), 'ZData', xd(f, 3));
                set(S{q}.rec(i),  'XData', xd(r, 1), 'YData', xd(r, 2), 'ZData', xd(r, 3));
                set(S{q}.hit(i),  'XData', xd(a, 1), 'YData', xd(a, 2), 'ZData', xd(a, 3));
            end
        end
        n_act = sum(cellfun(@(p) sum(p(:, j) > 0), sd.pen));
        set(hT, 'String', sprintf('$t = %.2f\\,\\mu$s', 1e6 * sd.t(j)));
        set(hN, 'String', sprintf('nodes touching a wall: %d / %d \\quad (displacements $\\times %g$)', n_act, sum(cellfun(@numel, sd.idx)), amp));
        set(hC, 'Value', 1e6 * sd.t(j));
        drawnow; write_frame(vw, fig, PREVIEW, out_dir, sd.tag, 'full', k);
    end
    if ~PREVIEW, close(vw); end
    close(fig); fprintf('%s full: %d frames\n', sd.tag, numel(frames));
end

%% ---------------------------------------------------------------------
function render_zoom(sd, out_dir, fps, PREVIEW)
% Close up of the stop that hits hardest, real (not amplified) displacements.
    amp = 1; half = 17; w_recent = 20;
    t0 = sd.t_first - 0.6e-6; t1 = sd.t_first + 2.4e-6;
    iw = sd.iw; nv = sd.nv(iw, :); Xs = sd.X(sd.idx{iw}, :);
    c0 = mean(Xs, 1) + 0.5 * sd.gap(iw) * nv;                                % centre between the tab and its wall
    cen = mean(sd.X(:, 1:2), 1); o = c0(1:2) - cen; o = o / norm(o); az = atan2d(-o(1), -o(2));      % from outside
    near = any(abs(sd.X(sd.skin(:), :) - c0) < 4 * half, 2); keepf = any(reshape(near, size(sd.skin)), 2);
    fig = new_fig(); ax = axes(fig, 'Position', [0.05 0.16 0.90 0.74]); hold(ax, 'on');
    h = patch(ax, 'Faces', sd.skin(keepf, :), 'Vertices', sd.X, 'FaceVertexCData', zeros(sd.nn, 1), 'FaceColor', 'interp', ...
        'EdgeColor', [0.25 0.30 0.38], 'EdgeAlpha', 0.20, 'FaceLighting', 'gouraud', 'AmbientStrength', 0.50, ...
        'DiffuseStrength', 0.70, 'SpecularStrength', 0.25);
    colormap(ax, disp_map()); clim(ax, [0 sd.umax]);
    cT = tab_colour(sd, iw);
    hf = plot3(ax, nan, nan, nan, 'o', 'MarkerSize', 9, 'MarkerFaceColor', cT, 'MarkerEdgeColor', 'w', 'LineWidth', 0.8);
    hr = plot3(ax, nan, nan, nan, 'o', 'MarkerSize', 9, 'MarkerFaceColor', [1.00 0.62 0.15], 'MarkerEdgeColor', 'w', 'LineWidth', 0.8);
    hh = plot3(ax, nan, nan, nan, 'o', 'MarkerSize', 10, 'MarkerFaceColor', [0.85 0.08 0.08], 'MarkerEdgeColor', 'w', 'LineWidth', 0.8);
    wall_plate(ax, Xs, nv, amp * sd.gap(iw), [0.30 0.30 0.35], 2.2, 0.85);                     % the wall
    axis(ax, 'equal'); axis(ax, 'off'); view(ax, az, 16 * sign(nv(3)));
    xlim(ax, c0(1) + [-half half] * 1.6); ylim(ax, c0(2) + [-half half] * 1.6); zlim(ax, c0(3) + [-half half]);
    camproj(ax, 'orthographic'); lights(ax);
    axi = axes(fig, 'Position', [0.60 0.095 0.36 0.13], 'Color', 'none'); hold(axi, 'on');
    tt = 1e6 * sd.t; iwn = sd.nw;
    plot(axi, tt, -sd.pen{iw}(iwn, :), '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.4);
    hC = xline(axi, 0, '-', 'Color', [0.85 0.08 0.08], 'LineWidth', 1.6);
    set(axi, 'FontSize', 11, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
    xlabel(axi, 'time [$\mu$s]', 'Interpreter', 'latex'); ylabel(axi, 'gap [$\mu$m]', 'Interpreter', 'latex');
    xlim(axi, 1e6 * [t0 t1]); ylim(axi, [-0.2 sd.gap(iw) * 1.5]);
    axo = overlay_axes(fig);
    hT = text(axo, 0.02, 0.97, '', 'FontSize', 24, 'VerticalAlignment', 'top', 'Interpreter', 'latex');
    hN = text(axo, 0.02, 0.905, '', 'FontSize', 14, 'VerticalAlignment', 'top', 'Color', [0.35 0.35 0.35], 'Interpreter', 'latex');
    text(axo, 0.98, 0.97, sprintf('shock %s', sd.label), 'FontSize', 20, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Interpreter', 'latex');
    text(axo, 0.98, 0.905, sprintf('stop %s, real displacements (not amplified)', stop_name(sd.labels{iw})), ...
        'FontSize', 14, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Color', [0.35 0.35 0.35], 'Interpreter', 'latex');
    if PREVIEW
        frames = arrayfun(@(tt) find(sd.t >= tt, 1), sd.t_first + [-0.5 -0.1 0 0.3 1.5] * 1e-6);
    else
        frames = find(sd.t >= t0, 1):find(sd.t >= t1, 1);
    end
    vw = open_video(out_dir, sd.tag, 'zoom', fps, PREVIEW);
    for k = 1:numel(frames)
        j = frames(k); u = disp_at(sd, j);
        set(h, 'Vertices', sd.X + amp * u, 'FaceVertexCData', vecnorm(u, 2, 2));
        a = sd.pen{iw}(:, j) > 0; r = any(sd.pen{iw}(:, max(1, j - w_recent):j) > 0, 2) & ~a; f = ~a & ~r;
        xd = Xs + amp * u(sd.idx{iw}, :);
        set(hf, 'XData', xd(f, 1), 'YData', xd(f, 2), 'ZData', xd(f, 3));
        set(hr, 'XData', xd(r, 1), 'YData', xd(r, 2), 'ZData', xd(r, 3));
        set(hh, 'XData', xd(a, 1), 'YData', xd(a, 2), 'ZData', xd(a, 3));
        set(hT, 'String', sprintf('$t = %.2f\\,\\mu$s', 1e6 * sd.t(j)));
        set(hN, 'String', sprintf('%d / %d nodes touching the wall', nnz(a), numel(a)));
        set(hC, 'Value', 1e6 * sd.t(j));
        drawnow; write_frame(vw, fig, PREVIEW, out_dir, sd.tag, 'zoom', k);
    end
    if ~PREVIEW, close(vw); end
    close(fig); fprintf('%s zoom: %d frames\n', sd.tag, numel(frames));
end
