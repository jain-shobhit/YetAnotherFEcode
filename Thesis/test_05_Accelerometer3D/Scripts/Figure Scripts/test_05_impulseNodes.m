%% =====================================================================
%  IMPULSE PER NODE - 3D accelerometer, cases D, U (coarse) and F (fine)
%
%  What e_I of camp3D_impact_table measures, as in the 2D figure of V2 at 0 deg:
%  the impulse of every contact node over the short window T_s of the table
%  (2, 6 and 3 us), reference (grey) against the ROM (colour), so the e_I in the
%  titles is the one of the table. One row per case, MT, RM-IR and RM-IR-SC in
%  the columns. A face is a surface here, not a line, so there is no position
%  along it: the nodes of each stop are sorted by the reference impulse, largest
%  first, and the stops follow one another.
%
%  Reference: FOM for D and U, RM m = 500 for F (no FOM on the fine mesh).
%  Writes figures/camp3D_eI_nodes.pdf/.png (D and U) and campFine_eI_nodes.pdf/.png (F).
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

res = fullfile(test_root, 'results', 'THESIS');
out_dir = fullfile(test_root, 'figures');
fom = 'FOMGA_Q5_K0.003125.mat';
cases = struct( ...
    'tag',  {'D', 'U', 'F'}, ...
    'dir',  {'Campaign3D_Sim1_h025', 'Campaign3D_Sim2_h025', 'CampaignFine_F1'}, ...
    'ref',  {fom, fom, 'ROM_RubinGA_Phi500_Q5_K0.000643.mat'}, ...
    'refname', {'FOM', 'FOM', 'RM, $m = 500$'}, ...
    'k',    {'0.003125', '0.003125', '0.000643'}, ...
    'm',    {1000, 200, 500}, ...
    'n_L',  {64, 64, 87}, ...
    'T_s',  {2e-6, 6e-6, 3e-6});
figs = struct('out', {'camp3D_eI_nodes', 'campFine_eI_nodes'}, 'tags', {{'D', 'U'}, {'F'}});
to_pNs = 1e6;                       % forces in uN (MPa * um^2): uN s -> pN s
fs = 8;
col = struct('MT', [0.165 0.471 0.839], 'IR', [0.902 0.494 0.133], 'SC', [0.553 0.290 0.682]);
grey = [0.75 0.75 0.75];

for G = figs
    n_row = numel(G.tags);
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17 1.5 + 4.5 * n_row], 'Visible', 'off');
    tl = tiledlayout(fig, n_row, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for p = 1:n_row
        C = cases(strcmp({cases.tag}, G.tags{p}));
        d = fullfile(res, C.dir);
        R0 = load(fullfile(d, C.ref), 'contact_force');
        cf0 = R0.contact_force;
        faces = 1:numel(cf0.labels);
        I0 = node_impulse(cf0, C.T_s);
        [x, i0, sep, mid] = layout(cf0, faces, I0);
        fprintf('\n=== %s: first %g us, %d nodes\n', C.tag, 1e6 * C.T_s, numel(i0));
        models = struct('name', {sprintf('MT, $m = %d$', C.m), sprintf('RM-IR, $n_L = %d$', C.n_L), ...
                                 sprintf('RM-IR-SC, $n_L = %d$', C.n_L)}, ...
            'file', {sprintf('ROM_MTGA_Phi%d_Q5_K%s.mat', C.m, C.k), ...
                     sprintf('ROM_RubinIRGGA_Phi%d_CC%03d_Q5_K%s.mat', C.m, C.n_L, C.k), ...
                     sprintf('ROM_RubinIRGSCGA_Phi%d_CC%03d_Q5_K%s.mat', C.m, C.n_L, C.k)}, ...
            'col', {col.MT, col.IR, col.SC});
        for k = 1:numel(models)
            L = load(fullfile(d, models(k).file), 'contact_force');
            A = node_impulse(L.contact_force, C.T_s);
            ax = nexttile(tl, (p - 1) * 3 + k); hold(ax, 'on');
            e = 100 * norm(A(i0) - I0(i0)) / norm(I0(i0));
            draw(ax, x, to_pNs * I0(i0), to_pNs * A(i0), sep, mid, cf0.labels(faces), ...
                models(k).col, grey, fs, p == 1 && k == 1, C.refname);
            title(ax, sprintf('(%c) %s, $e_I = %s$\\,\\%%', 'a' + (p - 1) * 3 + k - 1, models(k).name, num(e)), ...
                'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
            if k == 1
                ylabel(ax, {sprintf('%s, first %g $\\mu$s', C.tag, 1e6 * C.T_s), 'impulse per node [pN\,s]'}, ...
                    'Interpreter', 'latex');
            end
            fprintf('  %-26s e_I %6.2f %% | total %+6.2f %%\n', regexprep(models(k).name, '[\$\\{}]', ''), ...
                e, 100 * (sum(A(i0)) / sum(I0(i0)) - 1));
        end
    end
    xlabel(tl, 'contact node, sorted by the reference impulse within each stop', 'Interpreter', 'latex', 'FontSize', fs);
    exportgraphics(fig, fullfile(out_dir, [G.out '.pdf']), 'ContentType', 'vector');
    exportgraphics(fig, fullfile(out_dir, [G.out '.png']), 'Resolution', 300);
    close(fig);
    fprintf('Saved %s.pdf/.png\n', fullfile(out_dir, G.out));
end

%% =====================================================================
function [x, idx, sep, mid] = layout(cf, faces, I0)
% Rows of the faces one after the other, each sorted by the reference impulse.
    idx = []; sep = []; mid = [];
    for f = faces
        r = cf.rows{f}(:);
        [~, o] = sort(I0(r), 'descend');
        mid(end+1) = numel(idx) + 0.5 * (numel(r) + 1); %#ok<AGROW>
        idx = [idx; r(o)]; %#ok<AGROW>
        sep(end+1) = numel(idx) + 0.5; %#ok<AGROW>
    end
    sep = sep(1:end-1);
    x = (1:numel(idx))';
end

function draw(ax, x, y0, y, sep, mid, labels, c, grey, fs, want_legend, refname)
% Log axis: the impulse of a stop sits on a few corner nodes, and on a linear
% axis the rest of the face is flat on zero. Values below 1e-3 of the largest
% reference node are drawn on the floor of the axis.
    n = numel(x);
    top = 3 * max([y0; y]);
    lo = 1e-3 * max(y0);
    y0 = max(y0, lo); y = max(y, lo);
    bounds = [0.5, sep, n + 0.5];
    for j = 1:numel(bounds) - 1                       % one patch per face, no bridge between faces
        s = x > bounds(j) & x < bounds(j + 1);
        h0 = area(ax, x(s), y0(s), lo, 'FaceColor', grey, 'EdgeColor', [0.35 0.35 0.35], 'LineWidth', 0.4);
        h1 = plot(ax, x(s), y(s), '-', 'Color', c, 'LineWidth', 0.9);
        if j == 1, h = [h0 h1]; end
    end
    set(ax, 'YScale', 'log');
    ylim(ax, [lo top]); xlim(ax, [0.5 n + 0.5]);
    for s = sep, xline(ax, s, '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.5); end
    lab = regexprep(labels, '^stop_([A-D])_(top|bot)$', '$1$_{\\mathrm{$2}}$');
    for j = 1:numel(mid)
        text(ax, mid(j), 0.9 * top, lab{j}, 'Interpreter', 'latex', 'FontSize', fs - 1, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    end
    set(ax, 'XTick', [], 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'YGrid', 'on', 'YMinorGrid', 'off', 'GridAlpha', 0.12);
    ax.TitleHorizontalAlignment = 'left';
    if want_legend
        lg = legend(ax, h, {refname, 'ROM'}, 'Interpreter', 'latex', 'Box', 'off', 'FontSize', fs, ...
            'Orientation', 'horizontal');
        lg.Layout.Tile = 'north';
    end
end

function s = num(v)
% Two digits above 10, one decimal below, as in the tables.
    if v >= 9.95, s = sprintf('%.0f', v); else, s = sprintf('%.1f', v); end
end

function I = node_impulse(cf, T)
    t = cf.t(:)'; dt = t(2) - t(1);
    I = dt * full(sum(cf.F(:, t <= T + 1e-12), 2));
end
