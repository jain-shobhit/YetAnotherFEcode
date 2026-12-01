%% =====================================================================
%  3D ACCELEROMETER - zoom animation on the fine mesh (case F)
%  The stop that hits hardest, close up, with its wall, real displacements
%  (not amplified). The fine FOM stores the response of the contact nodes
%  only (y_contact, 3D displacement included), not the full field: the
%  nodes move with their true displacement, the skin around the stop is the
%  undeformed one translated by the mean displacement of the stop nodes
%  (the tab moves almost rigidly over the few microns drawn). Nodes are
%  red while they touch the wall, orange for 0.2 us afterwards.
%  Output: figures/animation/accel3D_F_zoom.mp4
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
PREVIEW = false;
fps = 30;                              % slow motion
half = 17; w_recent = 20;              % window half width [um], afterglow [samples]
folder = 'CampaignFine_F1'; fom_file = 'FOMGA_Q5_K0.000643.mat';
out_dir = fullfile(test_root, 'figures', 'animation');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
tabs = {'A', [0.835 0.369 0.000]; 'B', [0.902 0.624 0.000]; 'C', [0.580 0.240 0.690]; 'D', [0.000 0.560 0.500]};

%% --- Data -------------------------------------------------------------
d = fullfile(test_root, 'results', 'THESIS', folder);
Rc = load(fullfile(d, 'run_config.mat'), 'cfg', 'Interfaces');
F  = load(fullfile(d, fom_file), 't', 'y_contact');
t = F.t(:)';
M = load(fullfile(test_root, 'mesh', Rc.cfg.mesh_file), 'nodes', 'elements');
X = M.nodes; nn = size(X, 1);
labels = fieldnames(Rc.Interfaces)'; nI = numel(labels);
pen = cell(1, nI); pk = zeros(1, nI);
for i = 1:nI
    pen{i} = F.y_contact.(labels{i}).pen;
    pk(i) = max(pen{i}(:));
end
[~, iw] = max(pk); lbl = labels{iw}; I = Rc.Interfaces.(lbl); yc = F.y_contact.(lbl);
[nw, ~] = ind2sub(size(pen{iw}), find(pen{iw} == pk(iw), 1));
t_first = t(find(any(pen{iw} > 0, 1), 1));          % first contact of the stop that is shown
fprintf('hardest stop %s, peak penetration %.1f nm, first contact at %.2f us\n', lbl, 1e3 * pk(iw), 1e6 * t_first);
% do the interface nodes sit where the mesh file says? (indices follow the mesh file)
Xs = X(I.nodes(:), :);
fprintf('check: max |mesh - interface| = %.2g um\n', max(abs(Xs(:, 1) - I.coord_X(:))));
nv = I.normal(:)'; nv = nv / norm(nv); gap = mean(I.gap_nodes);
tk = regexp(lbl, '^stop_([A-D])_(top|bot)$', 'tokens', 'once');
cT = tabs{strcmp(tabs(:, 1), tk{1}), 2};
name = sprintf('%s, %s face', tk{1}, ternary_str(strcmp(tk{2}, 'top'), 'upper', 'lower'));

% skin around the stop (the full skin of 40k nodes is not needed)
c0 = mean(Xs, 1) + 0.5 * gap * nv;
[skin, ~] = getSkin3D(double(M.elements)); skin = skin.';
near = any(abs(X(skin(:), :) - c0) < 4 * half, 2); skin = skin(any(reshape(near, size(skin)), 2), :);
fprintf('skin faces around the stop: %d\n', size(skin, 1));
cen = mean(X(:, 1:2), 1); o = c0(1:2) - cen; o = o / norm(o); az = atan2d(-o(1), -o(2));

%% --- Figure -----------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [60 60 1280 720], 'Visible', 'off');
ax = axes(fig, 'Position', [0.05 0.16 0.90 0.74]); hold(ax, 'on');
h = patch(ax, 'Faces', skin, 'Vertices', X, 'FaceColor', [0.80 0.85 0.92], 'EdgeColor', [0.25 0.30 0.38], 'EdgeAlpha', 0.20, ...
    'FaceLighting', 'gouraud', 'AmbientStrength', 0.50, 'DiffuseStrength', 0.70, 'SpecularStrength', 0.25);
hf = plot3(ax, nan, nan, nan, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', cT, 'MarkerEdgeColor', 'none');
hr = plot3(ax, nan, nan, nan, 'o', 'MarkerSize', 5, 'MarkerFaceColor', [1.00 0.62 0.15], 'MarkerEdgeColor', 'none');
hh = plot3(ax, nan, nan, nan, 'o', 'MarkerSize', 6, 'MarkerFaceColor', [0.85 0.08 0.08], 'MarkerEdgeColor', 'none');
% the wall
cen_s = mean(Xs, 1); dd = Xs - cen_s; [~, ~, V] = svd(dd, 'econ'); e1 = V(:, 1)'; e2 = V(:, 2)';
s1 = 1.3 * max(abs(dd * e1')); s2 = 1.3 * max(abs(dd * e2')); p0 = cen_s + gap * nv;
patch(ax, 'Vertices', [p0 - s1*e1 - s2*e2; p0 + s1*e1 - s2*e2; p0 + s1*e1 + s2*e2; p0 - s1*e1 + s2*e2], 'Faces', [1 2 3 4], ...
    'FaceColor', [0.30 0.30 0.35], 'FaceAlpha', 0.85, 'EdgeColor', [0.30 0.30 0.35]);
axis(ax, 'equal'); axis(ax, 'off'); view(ax, az, 16 * sign(nv(3)));
xlim(ax, c0(1) + [-half half] * 1.6); ylim(ax, c0(2) + [-half half] * 1.6); zlim(ax, c0(3) + [-half half]);
camproj(ax, 'orthographic'); camlight(ax, 'headlight'); camlight(ax, 'left'); lighting(ax, 'gouraud');
axi = axes(fig, 'Position', [0.60 0.095 0.36 0.13], 'Color', 'none'); hold(axi, 'on');
tt = 1e6 * t;
plot(axi, tt, I.gap_nodes(nw) - yc.normal(nw, :), '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.4);
hC = xline(axi, 0, '-', 'Color', [0.85 0.08 0.08], 'LineWidth', 1.6);
set(axi, 'FontSize', 11, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
xlabel(axi, 'time [$\mu$s]', 'Interpreter', 'latex'); ylabel(axi, 'gap [$\mu$m]', 'Interpreter', 'latex');
t0 = t_first - 0.6e-6; t1 = t_first + 2.4e-6; xlim(axi, 1e6 * [t0 t1]); ylim(axi, [-0.2 gap * 1.5]);
axo = axes(fig, 'Position', [0 0 1 1], 'Visible', 'off'); hold(axo, 'on'); xlim(axo, [0 1]); ylim(axo, [0 1]);
hT = text(axo, 0.02, 0.97, '', 'FontSize', 24, 'VerticalAlignment', 'top', 'Interpreter', 'latex');
hN = text(axo, 0.02, 0.905, '', 'FontSize', 14, 'VerticalAlignment', 'top', 'Color', [0.35 0.35 0.35], 'Interpreter', 'latex');
text(axo, 0.98, 0.97, 'fine mesh, case F', 'FontSize', 20, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Interpreter', 'latex');
text(axo, 0.98, 0.905, sprintf('stop %s, real displacements (not amplified)', name), 'FontSize', 14, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'Color', [0.35 0.35 0.35], 'Interpreter', 'latex');

%% --- Frames -----------------------------------------------------------
if PREVIEW
    frames = arrayfun(@(tq) find(t >= tq, 1), t_first + [-0.5 -0.1 0 0.3 1.5] * 1e-6);
else
    frames = find(t >= t0, 1):find(t >= t1, 1);
    vw = VideoWriter(fullfile(out_dir, 'accel3D_F_zoom.mp4'), 'MPEG-4'); vw.FrameRate = fps; vw.Quality = 95; open(vw);
end
for k = 1:numel(frames)
    j = frames(k);
    u = squeeze(yc.U(:, :, j));                              % [nodes x 3], real displacement of the stop nodes
    set(h, 'Vertices', X + mean(u, 1));                      % the tab moves almost as a rigid body
    a = pen{iw}(:, j) > 0; r = any(pen{iw}(:, max(1, j - w_recent):j) > 0, 2) & ~a; f = ~a & ~r;
    xd = Xs + u;
    set(hf, 'XData', xd(f, 1), 'YData', xd(f, 2), 'ZData', xd(f, 3));
    set(hr, 'XData', xd(r, 1), 'YData', xd(r, 2), 'ZData', xd(r, 3));
    set(hh, 'XData', xd(a, 1), 'YData', xd(a, 2), 'ZData', xd(a, 3));
    set(hT, 'String', sprintf('$t = %.2f\\,\\mu$s', 1e6 * t(j)));
    set(hN, 'String', sprintf('%d / %d nodes touching the wall', nnz(a), numel(a)));
    set(hC, 'Value', 1e6 * t(j));
    drawnow;
    if PREVIEW
        exportgraphics(fig, fullfile(out_dir, sprintf('preview_F_zoom_%02d.png', k)), 'Resolution', 100);
    else
        writeVideo(vw, print(fig, '-RGBImage', '-r0'));
    end
end
if ~PREVIEW, close(vw); end
fprintf('F zoom: %d frames\n', numel(frames));

function s = ternary_str(c, a, b)
    if c, s = a; else, s = b; end
end
