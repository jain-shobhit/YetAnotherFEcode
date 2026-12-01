%% =====================================================================
%  V2 STRUCTURE - single-column figure for the executive summary
%
%    structure_V2   mesh of V2 with the anchors, the four contact interfaces
%                   (T, B, L, R), the walls with their gaps and the size of
%                   the mass. Width 8.5 cm (one column), vector PDF.
%  Same model and conventions as test_04_modelFigures (nodesets_V1_V2).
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
models   = struct('name', {'V2'}, 'mesh', {'DummyStructureAbaqus_V5.inp'});
n_modes  = 4;
def_max  = 100e-6;                  % largest displacement of the deformed shapes [m]
out_dir  = fullfile(test_root, 'figures');
fs = 11;
panel = 'abcd';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

% interface -> label colour and marker; anchors in black
ifc = struct('B', {{[0.835 0.369 0.000], 'o'}}, 'L', {{[0.902 0.624 0.000], 'd'}}, ...
             'R', {{[0.580 0.240 0.690], '^'}}, 'T', {{[0.000 0.560 0.500], 'v'}});
order = {'B', 'L', 'R', 'T'};
col_fill = [0.94 0.96 0.99];
col_edge = [0.50 0.54 0.62];

%% --- Models -----------------------------------------------------------
S = cell(1, numel(models));
for i = 1:numel(models)
    S{i} = FeStructure();
    S{i}.mesh_file    = models(i).mesh;
    S{i}.element_type = 'TRI3';
    S{i}.E = 165e9; S{i}.nu = 0.25; S{i}.rho = 2330; S{i}.thickness = 10e-6;
    S{i}.build();
end

%% --- Figure 1: node sets of V1 and V2, walls, gaps and dimensions -------
% (a), (b): meshes with the anchors and the contact nodes, the four walls (hatched,
% at their true position) with the gap of each, the size of the mass.
% (c): one of the four springs (the same in V1 and V2) with its dimensions.
% Walls: drawn at a fixed distance vis from the structure (not to scale), the true gap is in the label.
% Gaps from the B15F campaigns (wall = interface + gap along the normal).
vis = 30;
cfg_dir = {'Campaign2D_B15F_V5_dir045_m50'};
col_wall = [0.25 0.27 0.33];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 8.5 8.45]);
tl = tiledlayout(fig, 1, 1, 'TileSpacing', 'none', 'Padding', 'none');
for i = 1:numel(models)
    ax = nexttile(tl); hold(ax, 'on');
    X = 1e6 * S{i}.nodes; conn = S{i}.plot_connectivity();
    patch(ax, 'Faces', conn, 'Vertices', X, 'FaceColor', col_fill, 'EdgeColor', col_edge, 'LineWidth', 0.15);
    h = gobjects(1, 5); lab = cell(1, 5);
    Xa = X(S{i}.bc_nodes, :);
    h(1) = plot(ax, Xa(:, 1), Xa(:, 2), 's', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 3.6);
    lab{1} = sprintf('fixed (%d)', size(Xa, 1));
    for k = 1:numel(order)
        n = S{i}.node_sets.(order{k}); Xn = X(n, :);
        h(k + 1) = plot(ax, Xn(:, 1), Xn(:, 2), ifc.(order{k}){2}, 'Color', ifc.(order{k}){1}, ...
            'MarkerFaceColor', ifc.(order{k}){1}, 'MarkerSize', ternary(numel(n) > 30, 2.4, 3.6), 'LineStyle', 'none');
        lab{k + 1} = sprintf('%s (%d)', order{k}, numel(n));
    end
    % walls: hatched line at interface + gap, label with the gap
    C = load(fullfile(test_root, 'results', 'THESIS', cfg_dir{i}, 'run_config.mat'), 'Interfaces');
    for k = 1:numel(order)
        I = C.Interfaces.(order{k}); nv = I.normal(:)'; g = 1e6 * I.gap_nodes(1);
        Xn = X(S{i}.node_sets.(order{k}), :);
        if nv(1) ~= 0                                  % wall normal to x: R, L
            xf = mean(1e6 * I.coord_X); xw = xf + vis * nv(1); ext = [min(Xn(:, 2)) max(Xn(:, 2))] + [-14 14];
            wall(ax, [xw ext(1)], [xw ext(2)], nv, col_wall);
            dimline(ax, [xf mean(ext)], [xw mean(ext)], '', fs - 1, [0 0], 0);
            text(ax, xw + nv(1) * 30, mean(ext), sprintf('$g_\\mathrm{%s} = %.3g\\,\\mu$m', order{k}, g), ...
                'Interpreter', 'latex', 'FontSize', fs - 1, 'Color', ifc.(order{k}){1}, ...
                'Rotation', 90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
        else                                           % wall normal to y: T, B
            yf = mean(1e6 * I.coord_Y); yw = yf + vis * nv(2); ext = [min(Xn(:, 1)) max(Xn(:, 1))] + [-14 14];
            wall(ax, [ext(1) yw], [ext(2) yw], nv, col_wall);
            dimline(ax, [mean(ext) yf], [mean(ext) yw], '', fs - 1, [0 0], 0);
            text(ax, mean(ext), yw + nv(2) * 28, sprintf('$g_\\mathrm{%s} = %.3g\\,\\mu$m', order{k}, g), ...
                'Interpreter', 'latex', 'FontSize', fs - 1, 'Color', ifc.(order{k}){1}, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
        end
    end
    % size of the mass
    dimline(ax, [0 190], [500 190], '$500\,\mu$m', fs - 1, [0 14], 0);
    dimline(ax, [604 -400], [604 100], '$500\,\mu$m', fs - 1, [16 0], 90);
    axis(ax, 'equal'); axis(ax, 'off');
    xlim(ax, [-76 640]); ylim(ax, [-497 215]);
    plot(ax, [-76 640 -76 640], [-497 -497 215 215], '.', 'Color', [0.99 0.99 0.99], 'MarkerSize', 2);   % keeps the margins when the export trims the white border
        fprintf('%s: %d nodes, %d elements, %d fixed nodes\n', models(i).name, size(X, 1), size(conn, 1), size(Xa, 1));
end

export_fig2(fig, fullfile(out_dir, 'structure_V2'));

%% =====================================================================
function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end

function wall(ax, p, q, nv, c)
% Hatched wall from p to q; the material is on the side of -nv (hatching outside, along +nv).
    plot(ax, [p(1) q(1)], [p(2) q(2)], '-', 'Color', c, 'LineWidth', 1.4);
    L = hypot(q(1) - p(1), q(2) - p(2)); t = (q - p) / L; n = 9;
    for s = 0:12:L
        a = p + s * t; b = a + n * (nv + t);
        plot(ax, [a(1) b(1)], [a(2) b(2)], '-', 'Color', c, 'LineWidth', 0.5);
    end
end

function dimline(ax, p, q, txt, fs, off, rot)
% Dimension line from p to q with end ticks and the label at the middle, shifted by off.
    d = (q - p) / norm(q - p); nrm = [-d(2) d(1)]; tk = 5;
    plot(ax, [p(1) q(1)], [p(2) q(2)], '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 0.5);
    for e = [p; q]'
        plot(ax, e(1) + tk * [-nrm(1) nrm(1)], e(2) + tk * [-nrm(2) nrm(2)], '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 0.5);
    end
    m = (p + q) / 2 + off;
    text(ax, m(1), m(2), txt, 'Interpreter', 'latex', 'FontSize', fs, 'Rotation', rot, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end

function export_fig2(fig, base)
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [base '.png'], 'Resolution', 300);
    fprintf('  %s.{pdf,png}\n', base);
end
