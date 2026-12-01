%% =====================================================================
%  MODEL FIGURES - Section "Two-Dimensional Structures"
%
%    nodesets_V1_V2   meshes of V1 (a) and V2 (b) in one figure: anchors and
%                     the four contact interfaces (T, B, L, R)
%    modes_V1         first four vibration modes of V1 on the deformed mesh
%                     (largest displacement scaled to 100 um), colour = the
%                     displacement magnitude normalised to its maximum
%
%  Same model as test_04_main: SI units, E = 165 GPa, nu = 0.25,
%  rho = 2330 kg/m^3, thickness 10 um, TRI3. V1 = DummyStructureAbaqus_V4,
%  V2 = _V5. Style of the other figures: LaTeX labels, 8 pt at final size,
%  vector PDF.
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
models   = struct('name', {'V1', 'V2'}, 'mesh', {'DummyStructureAbaqus_V4.inp', 'DummyStructureAbaqus_V5.inp'});
n_modes  = 4;
def_max  = 100e-6;                  % largest displacement of the deformed shapes [m]
out_dir  = fullfile(test_root, 'figures');
fs = 8;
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
cfg_dir = {'Campaign2D_B15F_V4_dir000', 'Campaign2D_B15F_V5_dir045_m50'};
col_wall = [0.25 0.27 0.33];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 20 9.4]);
tl = tiledlayout(fig, 1, 9, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:numel(models)
    ax = nexttile(tl, [1 3]); hold(ax, 'on');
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
            dimline(ax, [xf mean(ext)], [xw mean(ext)], '', fs - 2, [0 0], 0);
            text(ax, xw + nv(1) * 30, mean(ext), sprintf('$g_\\mathrm{%s} = %.3g\\,\\mu$m', order{k}, g), ...
                'Interpreter', 'latex', 'FontSize', fs - 2, 'Color', ifc.(order{k}){1}, ...
                'Rotation', 90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
        else                                           % wall normal to y: T, B
            yf = mean(1e6 * I.coord_Y); yw = yf + vis * nv(2); ext = [min(Xn(:, 1)) max(Xn(:, 1))] + [-14 14];
            wall(ax, [ext(1) yw], [ext(2) yw], nv, col_wall);
            dimline(ax, [mean(ext) yf], [mean(ext) yw], '', fs - 2, [0 0], 0);
            text(ax, mean(ext), yw + nv(2) * 28, sprintf('$g_\\mathrm{%s} = %.3g\\,\\mu$m', order{k}, g), ...
                'Interpreter', 'latex', 'FontSize', fs - 2, 'Color', ifc.(order{k}){1}, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
        end
    end
    plot(ax, [-47 4 4 -47 -47], [-45 -45 187 187 -45], '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.5);   % spring of (c)
    % size of the mass
    dimline(ax, [0 190], [500 190], '$500\,\mu$m', fs - 2, [0 14], 0);
    dimline(ax, [604 -400], [604 100], '$500\,\mu$m', fs - 2, [16 0], 90);
    axis(ax, 'equal'); axis(ax, 'off');
    xlim(ax, [-74 632]); ylim(ax, [-505 218]);
    title(ax, sprintf('(%s) %s', panel(i), models(i).name), 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    legend(ax, h, lab, 'Interpreter', 'latex', 'FontSize', fs - 2, 'NumColumns', 3, 'Box', 'off', ...
        'Location', 'southoutside');
    fprintf('%s: %d nodes, %d elements, %d fixed nodes\n', models(i).name, size(X, 1), size(conn, 1), size(Xa, 1));
end

% (c) one spring: outer leg, cross bar, inner leg, head joined to the mass.
% The horizontal axis is stretched (x2.5) to make the 3 um beams readable.
ax = nexttile(tl, [1 3]); hold(ax, 'on');
rects = {[-40 -35 3 210], [-40 -35 18 10], [-25 -35 3 110], [-25 75 25 25]};   % [x y w h]
for r = rects
    q = r{1}; patch(ax, q(1) + [0 q(3) q(3) 0], q(2) + [0 0 q(4) q(4)], col_fill, 'EdgeColor', col_edge, 'LineWidth', 0.7);
end
patch(ax, [0 14 14 0], [-80 -80 100 100], col_fill, 'EdgeColor', 'none');
plot(ax, [0 0], [-80 75], '-', 'Color', col_edge, 'LineWidth', 0.7);
plot(ax, [0 14], [100 100], '-', 'Color', col_edge, 'LineWidth', 0.7);
plot(ax, [-40 -38.5 -37], 175 * ones(1, 3), 's', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 3.6);
text(ax, -33, 175, 'fixed nodes', 'Interpreter', 'latex', 'FontSize', fs - 1, 'VerticalAlignment', 'middle');
text(ax, 8, 10, 'mass', 'Interpreter', 'latex', 'FontSize', fs - 1, 'HorizontalAlignment', 'center', 'Rotation', 90);
fd = fs - 1;
dimline(ax, [-56 -35], [-56 175], '$210$', fd, [-6 0], 90);              % outer leg length
dimline(ax, [-8 -35], [-8 75], '$110$', fd, [-4 0], 90);                  % inner leg length
dimline(ax, [-40 150], [-37 150], '$3$', fd, [0 11], 0);                  % beam width
dimline(ax, [-25 45], [-22 45], '$3$', fd, [0 11], 0);                    % beam width
dimline(ax, [-37 10], [-25 10], '$12$', fd, [0 11], 0);                   % gap between the beams
dimline(ax, [-40 -49], [-22 -49], '$18$', fd, [0 -11], 0);                % cross bar width
dimline(ax, [-47 -35], [-47 -25], '$10$', fd, [-4.5 0], 90);                % cross bar height
dimline(ax, [-25 112], [0 112], '$25$', fd, [0 11], 0);                   % head
dimline(ax, [-31 75], [-31 100], '$25$', fd, [-3.5 0], 90);               % head
text(ax, -30, -78, 'all dimensions in $\mu$m', 'Interpreter', 'latex', 'FontSize', fs - 2, 'HorizontalAlignment', 'center');
axis(ax, 'off'); daspect(ax, [1 2.5 1]);
xlim(ax, [-66 18]); ylim(ax, [-88 192]);
title(ax, '(c) spring', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
ax.TitleHorizontalAlignment = 'left';
export_fig2(fig, fullfile(out_dir, 'nodesets_V1_V2'));

%% --- Figure 2: first four modes of V1 ---------------------------------
V = S{1};
V.compute_eigenmodes(n_modes);
X = V.nodes; conn = V.plot_connectivity();
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 12.5 9.2]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'tight', 'Padding', 'compact');
Xd = cell(1, n_modes); mag = cell(1, n_modes);
for m = 1:n_modes
    v = reshape(V.mode_shapes(:, m), V.MeshObj.nDOFPerNode, []).';
    mag{m} = sqrt(sum(v .^ 2, 2));                     % max = 1 (nodal normalisation)
    Xd{m}  = 1e6 * (X + def_max * v(:, 1:2) / max(mag{m}));
end
allx = cell2mat(Xd(:)); lim = [min(allx); max(allx)]; pad = 0.01 * max(lim(2, :) - lim(1, :));
for m = 1:n_modes
    ax = nexttile(tl); hold(ax, 'on');
    patch(ax, 'Faces', conn, 'Vertices', Xd{m}, 'FaceVertexCData', mag{m}, 'FaceColor', 'interp', ...
        'EdgeColor', [0.1 0.1 0.1], 'EdgeAlpha', 0.22, 'LineWidth', 0.1);
    axis(ax, 'equal'); axis(ax, 'off');
    xlim(ax, [lim(1, 1) - pad, lim(2, 1) + pad]); ylim(ax, [lim(1, 2) - pad, lim(2, 2) + pad]);
    clim(ax, [0 1]); colormap(ax, parula(256));
    title(ax, sprintf('(%s) Mode %d: %.4g kHz', panel(m), m, V.frequencies(m) / 1e3), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    fprintf('V1 mode %d: %.1f Hz\n', m, V.frequencies(m));
end
cb = colorbar(ax); cb.Layout.Tile = 'east';
cb.Label.Interpreter = 'latex'; cb.Label.String = '$|\mathbf{\Phi}|$'; cb.Label.FontSize = fs;
cb.TickLabelInterpreter = 'latex'; cb.FontSize = fs; cb.LineWidth = 0.6;
export_fig2(fig, fullfile(out_dir, 'modes_V1'));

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
