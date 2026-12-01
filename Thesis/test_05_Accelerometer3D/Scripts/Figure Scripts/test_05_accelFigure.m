%% =====================================================================
%  3D ACCELEROMETER - single-column figure for the executive summary
%
%    structure_3D   the coarse mesh seen from above (upper face of the proof
%                   mass, stoppers A-D, upper anchors) and from below (lower
%                   face, stoppers A-D, lower anchors), one above the other.
%                   Width 8.5 cm (one column); no legend: tabs are labelled
%                   in the figure, filled = upper face, open = lower face.
%  Same model as test_05_modelFigures (nodesets_3D_persp).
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
n_modes = 4;
def_max = 40;                       % largest displacement of the deformed shapes [um]
out_dir = fullfile(test_root, 'figures');
fs = 10;
panel = 'abcd';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

col_fill = [0.94 0.96 0.99];
col_edge = [0.50 0.54 0.62];
tabs = {'A', [0.835 0.369 0.000], 'o'; 'B', [0.902 0.624 0.000], 'd'; ...
        'C', [0.580 0.240 0.690], '^'; 'D', [0.000 0.560 0.500], 'v'};
col_anchor = [0 0 0];
z_top = 30.3; z_bot = 0.0; z_anc = [52.3, -2.18]; tol = 1e-3;
tab = { 'A', [-202.875 -172.875], [-115.000 -105.000]
        'B', [ 172.875  202.875], [-115.000 -105.000]
        'C', [-151.350 -121.350], [ 139.825  149.825]
        'D', [ 162.875  192.875], [ 139.825  149.825] };

%% --- Model (as in test_05_main) ---------------------------------------
box = @(x, y, z) [x(1)-tol x(2)+tol; y(1)-tol y(2)+tol; z-tol z+tol];
specs = struct();
for it = 1:size(tab, 1)
    specs.(['stop_' tab{it,1} '_top']) = struct('box', box(tab{it,2}, tab{it,3}, z_top));
    specs.(['stop_' tab{it,1} '_bot']) = struct('box', box(tab{it,2}, tab{it,3}, z_bot));
end
specs.anchor = [struct('box', [-inf inf; -inf inf; z_anc(1)-tol z_anc(1)+tol]), ...
                struct('box', [-inf inf; -inf inf; z_anc(2)-tol z_anc(2)+tol])];

S = FeStructure();
S.mesh_file    = 'Accel3D_V1.mat';
S.element_type = 'WED15';
S.E = 168e3; S.nu = 0.23; S.rho = 2.33e-15;
S.set_specs = specs;
S.bc_sets   = {'anchor'};
S.build();
X = S.nodes;                                        % [um]
[skin, ~] = getSkin3D(S.elements);
skin = skin.';
fprintf('%d nodes, %d elements, %d skin faces\n', size(X, 1), size(S.elements, 1), size(skin, 1));

%% --- Figure: node sets, above and below ---------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 8.5 9.2]);
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'none');
face  = {'top', 'bot'};
zlev  = [z_anc(1), z_anc(2)];
elev  = [32, -32];
title_str = {'upper face', 'lower face'};
lim = [min(X); max(X)];
for p = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    patch(ax, 'Faces', skin, 'Vertices', X, 'FaceColor', 'w', 'EdgeColor', col_edge, 'LineWidth', 0.1, ...
        'FaceLighting', 'none');
    off = sign(elev(p)) * 0.8;                       % lift the markers off the surface
    for k = 1:size(tabs, 1)
        n = S.node_sets.(['stop_' tabs{k, 1} '_' face{p}]);
        if p == 1, fcol = tabs{k, 2}; else, fcol = 'w'; end     % upper: filled, lower: open
        plot3(ax, X(n, 1), X(n, 2), X(n, 3) + off, tabs{k, 3}, 'Color', tabs{k, 2}, ...
            'MarkerFaceColor', fcol, 'MarkerSize', 3.4, 'LineWidth', 0.9, 'LineStyle', 'none');
        c = mean(X(n, :), 1);
        u = c(1:2) - mean(lim(:, 1:2)); u = u / norm(u);          % label pushed outwards
        text(ax, c(1) + 55 * u(1), c(2) + 55 * u(2), c(3) + off, ['$\mathrm{' tabs{k, 1} '}_\mathrm{' face{p} '}$'], 'Interpreter', 'latex', ...
            'FontSize', fs, 'Color', tabs{k, 2}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    end
    a = S.node_sets.anchor; a = a(abs(X(a, 3) - zlev(p)) < 0.01);
    plot3(ax, X(a, 1), X(a, 2), X(a, 3) + off, 's', 'Color', col_anchor, ...
        'MarkerFaceColor', col_anchor, 'MarkerSize', 3.2, 'LineStyle', 'none');
    axis(ax, 'equal'); axis(ax, 'off'); view(ax, -32, elev(p));
    xlim(ax, [lim(1, 1) - 25, lim(2, 1) + 25]); ylim(ax, [lim(1, 2) - 25, lim(2, 2) + 125]); zlim(ax, [lim(1, 3) - 2, lim(2, 3) + 2]);
    text(ax, 0, 1, sprintf('(%s) %s', panel(p), title_str{p}), 'Units', 'normalized', 'Interpreter', 'latex', ...
        'FontSize', fs, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    camproj(ax, 'perspective'); camva(ax, 6);        % narrow field of view: mild perspective
    fprintf('(%s) %s: anchors %d\n', panel(p), face{p}, numel(a));
end
export_fig2(fig, fullfile(out_dir, 'structure_3D'), true);

%% --- Figure: upper face only ---------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 8.5 5.4]);
tl = tiledlayout(fig, 1, 1, 'TileSpacing', 'compact', 'Padding', 'none');
face  = {'top', 'bot'};
zlev  = [z_anc(1), z_anc(2)];
elev  = [32, -32];
title_str = {'upper face', 'lower face'};
lim = [min(X); max(X)];
for p = 1
    ax = nexttile(tl); hold(ax, 'on');
    patch(ax, 'Faces', skin, 'Vertices', X, 'FaceColor', 'w', 'EdgeColor', col_edge, 'LineWidth', 0.1, ...
        'FaceLighting', 'none');
    off = sign(elev(p)) * 0.8;                       % lift the markers off the surface
    for k = 1:size(tabs, 1)
        n = S.node_sets.(['stop_' tabs{k, 1} '_' face{p}]);
        if p == 1, fcol = tabs{k, 2}; else, fcol = 'w'; end     % upper: filled, lower: open
        plot3(ax, X(n, 1), X(n, 2), X(n, 3) + off, tabs{k, 3}, 'Color', tabs{k, 2}, ...
            'MarkerFaceColor', fcol, 'MarkerSize', 3.4, 'LineWidth', 0.9, 'LineStyle', 'none');
        c = mean(X(n, :), 1);
        u = c(1:2) - mean(lim(:, 1:2)); u = u / norm(u);          % label pushed outwards
        text(ax, c(1) + 55 * u(1), c(2) + 55 * u(2), c(3) + off, tabs{k, 1}, 'Interpreter', 'latex', ...
            'FontSize', fs, 'Color', tabs{k, 2}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    end
    a = S.node_sets.anchor; a = a(abs(X(a, 3) - zlev(p)) < 0.01);
    plot3(ax, X(a, 1), X(a, 2), X(a, 3) + off, 's', 'Color', col_anchor, ...
        'MarkerFaceColor', col_anchor, 'MarkerSize', 3.2, 'LineStyle', 'none');
    axis(ax, 'equal'); axis(ax, 'off'); view(ax, -32, elev(p));
    xlim(ax, [lim(1, 1) - 40, lim(2, 1) + 60]); ylim(ax, [lim(1, 2) - 25, lim(2, 2) + 40]); zlim(ax, [lim(1, 3) - 2, lim(2, 3) + 2]);
        camproj(ax, 'perspective'); camva(ax, 6);        % narrow field of view: mild perspective
    fprintf('(%s) %s: anchors %d\n', panel(p), face{p}, numel(a));
end
export_fig2(fig, fullfile(out_dir, 'structure_3D_top'), true);


%% =====================================================================
function export_fig2(fig, base, vector)
% The deformed meshes have thousands of edges: as vectors the PDF is >16 MB,
% so the modes are embedded as a 300 dpi image.
    if vector, ct = 'vector'; else, ct = 'image'; end
    exportgraphics(fig, [base '.pdf'], 'ContentType', ct, 'Resolution', 300);
    exportgraphics(fig, [base '.png'], 'Resolution', 300);
    fprintf('  %s.{pdf,png}\n', base);
end
