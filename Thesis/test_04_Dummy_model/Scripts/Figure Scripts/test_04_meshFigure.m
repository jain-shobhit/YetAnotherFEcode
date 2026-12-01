%% =====================================================================
%  MESH FIGURE - 2D benchmark for the thesis
%
%  Draws the 2D model used in the thesis (folded springs, four bumpstops,
%  DummyStructureAbaqus_V5.inp): (a) the whole model with the anchors and the
%  four contact interfaces, each with its wall and gap; (b) a zoom on the
%  upper folded spring, where the mesh is finest.
%
%  The gaps (1.5-5 um) are invisible against a 540 um model, so the walls are
%  drawn at a fixed visual offset and the actual gap is written next to them.
%  Gaps and directions are the ones in test_04_main.m: keep the two in sync.
%
%  Output: figures/mesh_V5.pdf (vector) and figures/mesh_V5.png.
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
mesh_file = 'DummyStructureAbaqus_V5.inp';
% label | wall normal (unit, towards the wall) | gap [um]
ifaces = { 'T', [ 0  1], 5.0
           'B', [ 0 -1], 1.5
           'L', [-1  0], 5.0
           'R', [ 1  0], 1.5 };
wall_offset = 14;                 % visual distance of the wall [um]
zoom_box    = [-45 8; -45 108];   % [xmin xmax; ymin ymax] of panel (b) [um]
out_dir     = fullfile(test_root, 'figures');
out_name    = 'mesh_V5';

col_mesh  = [0.86 0.89 0.94];
col_edge  = [0.45 0.47 0.52];
col_iface = [0.80 0.20 0.15];
col_wall  = [0.15 0.15 0.15];

%% --- Model ------------------------------------------------------------
S = FeStructure();
S.mesh_file    = mesh_file;
S.element_type = 'TRI3';
S.build();
X    = 1e6 * S.nodes;              % [um]
conn = S.plot_connectivity();

%% --- Figure -----------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 9.5]);
tl  = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) whole model
ax1 = nexttile(tl, [1 2]);
draw_mesh(ax1, X, conn, col_mesh, col_edge, 0.25);
draw_anchors(ax1, X(S.bc_nodes, :));
for i = 1:size(ifaces, 1)
    n = S.node_sets.(ifaces{i, 1});
    draw_interface(ax1, X(n, :), ifaces{i, 2}, ifaces{i, 3}, ifaces{i, 1}, ...
        wall_offset, col_iface, col_wall);
end
rectangle(ax1, 'Position', [zoom_box(1,1) zoom_box(2,1) diff(zoom_box(1,:)) diff(zoom_box(2,:))], ...
    'EdgeColor', [0.2 0.4 0.8], 'LineWidth', 0.9, 'LineStyle', '--');
axis(ax1, 'equal');
xlim(ax1, [-60 545]); ylim(ax1, [-490 190]);
xlabel(ax1, '$x$ [$\mu$m]', 'Interpreter', 'latex');
ylabel(ax1, '$y$ [$\mu$m]', 'Interpreter', 'latex');
title(ax1, '(a)', 'Interpreter', 'latex');
style_axes(ax1);

% (b) zoom on the upper folded spring
ax2 = nexttile(tl);
draw_mesh(ax2, X, conn, col_mesh, col_edge, 0.4);
draw_anchors(ax2, X(S.bc_nodes, :));
axis(ax2, 'equal');
xlim(ax2, zoom_box(1, :)); ylim(ax2, zoom_box(2, :));
xlabel(ax2, '$x$ [$\mu$m]', 'Interpreter', 'latex');
title(ax2, '(b)', 'Interpreter', 'latex');
style_axes(ax2);
set(ax2, 'XColor', [0.2 0.4 0.8], 'YColor', [0.2 0.4 0.8]);

fprintf('%s: %d nodes, %d elements, %d anchored nodes\n', mesh_file, ...
    size(X, 1), size(conn, 1), numel(S.bc_nodes));
for i = 1:size(ifaces, 1)
    fprintf('  interface %s: %d nodes, gap %.1f um\n', ifaces{i, 1}, ...
        numel(S.node_sets.(ifaces{i, 1})), ifaces{i, 3});
end

%% --- Export -----------------------------------------------------------
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
exportgraphics(fig, fullfile(out_dir, [out_name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, [out_name '.png']), 'Resolution', 300);
fprintf('Saved %s.{pdf,png} in %s\n', out_name, out_dir);

%% =====================================================================
function draw_mesh(ax, X, conn, fc, ec, lw)
    patch(ax, 'Faces', conn, 'Vertices', X, 'FaceColor', fc, ...
        'EdgeColor', ec, 'LineWidth', lw);
    hold(ax, 'on');
end

function draw_anchors(ax, Xa)
    plot(ax, Xa(:, 1), Xa(:, 2), 'k^', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
end

function draw_interface(ax, Xi, nrm, gap, label, off, ci, cw)
    % Contact nodes, the wall at a visual offset along the normal, hatching on
    % the far side of the wall, and the label with the actual gap.
    t   = [-nrm(2) nrm(1)];                      % tangent
    s   = Xi * t.';
    [s, o] = sort(s);  Xi = Xi(o, :);
    plot(ax, Xi(:, 1), Xi(:, 2), '-', 'Color', ci, 'LineWidth', 2.2);
    base = mean(Xi * nrm.') + off;               % wall position along nrm
    ext  = 0.12 * (s(end) - s(1)) + 4;           % wall overhang
    sw   = [s(1) - ext, s(end) + ext];
    P    = base * nrm + sw.' * t;                % wall end points
    plot(ax, P(:, 1), P(:, 2), '-', 'Color', cw, 'LineWidth', 1.4);
    nh = max(4, round(diff(sw) / 8));
    sh = linspace(sw(1), sw(2), nh);
    for k = 1:nh
        a = base * nrm + sh(k) * t;
        b = a + 6 * nrm + 4 * t;
        plot(ax, [a(1) b(1)], [a(2) b(2)], '-', 'Color', cw, 'LineWidth', 0.6);
    end
    c = base * nrm + mean(sw) * t + 22 * nrm;
    if abs(nrm(1)) > 0.5, rot = 90; else, rot = 0; end
    text(ax, c(1), c(2), sprintf('%s,\\ $g = %.1f\\,\\mu$m', label, gap), ...
        'Interpreter', 'latex', 'HorizontalAlignment', 'center', ...
        'Rotation', rot, 'FontSize', 8);
end

function style_axes(ax)
    set(ax, 'FontSize', 8, 'TickLabelInterpreter', 'latex', 'Box', 'on', ...
        'Layer', 'top', 'LineWidth', 0.6);
end
