%% =====================================================================
%  IMPULSE MAP - single-column figure for the executive summary
%
%  Fine mesh (case F, window T_s = 3 us): the impulse per node on one stop only,
%  D on the upper face, 2 x 2 maps: (a) reference RM m = 500, (b) MT, (c) RM-IR,
%  (d) RM-IR-SC (n_L = 87), one logarithmic colour bar, e_I over all the contact
%  nodes above each map. Same data, window and e_I as test_05_impulseMaps
%  (campFine_eI_maps). Output: summary_eI_map.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

res = fullfile(test_root, 'results', 'THESIS');
out_dir = fullfile(test_root, 'figures');
fom = 'FOMGA_Q5_K0.003125.mat';
cases = struct( ...
    'tag',  {'F'}, ...
    'out',  {'summary_eI_map'}, ...
    'dir',  {'CampaignFine_F1'}, ...
    'ref',  {'ROM_RubinGA_Phi500_Q5_K0.000643.mat'}, ...
    'refname', {'RM, $m = 500$'}, ...
    'k',    {'0.000643'}, ...
    'm',    {500}, ...
    'n_L',  {87}, ...
    'T_s',  {3e-6}, ...
    'marks', {false});
gap_merge = 100e-9;                 % as in test_05_impactTable
gap_wave  = 500e-9;
to_pNs = 1e6;                       % forces in uN (MPa * um^2): uN s -> pN s
fs = 7;

for C = cases
    d = fullfile(res, C.dir);
    R0 = load(fullfile(d, C.ref), 'contact_force', 'Interfaces');
    cf0 = R0.contact_force;
    lbl = 'stop_D_top'; f = find(strcmp(cf0.labels, lbl));
    files = {C.ref, sprintf('ROM_MTGA_Phi%d_Q5_K%s.mat', C.m, C.k), ...
             sprintf('ROM_RubinIRGGA_Phi%d_CC%03d_Q5_K%s.mat', C.m, C.n_L, C.k), ...
             sprintf('ROM_RubinIRGSCGA_Phi%d_CC%03d_Q5_K%s.mat', C.m, C.n_L, C.k)};
    names = {C.refname, sprintf('MT, $m = %d$', C.m), sprintf('RM-IR, $n_L = %d$', C.n_L), ...
             sprintf('RM-IR-SC, $n_L = %d$', C.n_L)};
    I = cell(1, 4);
    I{1} = to_pNs * node_impulse(cf0, C.T_s);
    for k = 2:4
        L = load(fullfile(d, files{k}), 'contact_force');
        I{k} = to_pNs * node_impulse(L.contact_force, C.T_s);
    end
    % colour scale of the same face as in campFine_eI_maps (the four stops hit first)
    w0 = waves(contact_impacts(cf0, gap_merge), gap_wave);
    faces = find(endsWith(cf0.labels, w0(1).side));
    rows_all = cell2mat(cellfun(@(q) q(:), cf0.rows(faces), 'UniformOutput', false)');
    hi = max(cellfun(@(v) max(v(rows_all)), I));
    lo = 1e-3 * max(I{1}(rows_all));

    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 8.5 5.0], 'Visible', 'off');
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'none');
    s = R0.Interfaces.(lbl);
    assert(isequal(cf0.rows{f}(:), s.rom_idx(:)), 'rows of %s do not follow Interfaces.', lbl);
    x = s.coord_X(:) - min(s.coord_X); y = s.coord_Y(:) - min(s.coord_Y);
    tri = delaunay(x, y); r = cf0.rows{f}(:);
    for k = 1:4
        ax = nexttile(tl); hold(ax, 'on');
        v = log10(max(I{k}(r), lo));
        patch(ax, 'Faces', tri, 'Vertices', [x y], 'FaceVertexCData', v, 'FaceColor', 'interp', 'EdgeColor', 'none');
        axis(ax, 'equal'); xlim(ax, [0 max(x)]); ylim(ax, [0 max(y)]);
        clim(ax, log10([lo hi]));
        set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
            'LineWidth', 0.5, 'XTick', 0:10:30, 'YTick', [0 10]);
        if k <= 2, ax.XTickLabel = []; end
        if mod(k, 2) == 0, ax.YTickLabel = []; end
        e = 'reference';
        if k > 1, e = sprintf('$e_I = %s$\\,\\%%', num(100 * norm(I{k} - I{1}) / norm(I{1}))); end
        title(ax, {sprintf('(%c) %s', 'a' + k - 1, names{k}), e}, 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        fprintf('  (%c) %s: e_I = %s\n', 'a' + k - 1, names{k}, e);
    end
    colormap(fig, parula(256));
    cb = colorbar(ax); cb.Layout.Tile = 'east';
    tk = ceil(log10(lo)):floor(log10(hi));
    cb.Ticks = tk; cb.TickLabels = arrayfun(@(p) sprintf('$10^{%d}$', p), tk, 'UniformOutput', false);
    cb.TickLabelInterpreter = 'latex'; cb.FontSize = fs;
    cb.Label.Interpreter = 'latex'; cb.Label.String = 'impulse per node [pN\,s]'; cb.Label.FontSize = fs;
    xlabel(tl, '$x$ along the stop [$\mu$m]', 'Interpreter', 'latex', 'FontSize', fs);
    exportgraphics(fig, fullfile(out_dir, [C.out '.pdf']), 'ContentType', 'vector');
    exportgraphics(fig, fullfile(out_dir, [C.out '.png']), 'Resolution', 300);
    close(fig);
    fprintf('Saved %s.pdf/.png\n', fullfile(out_dir, C.out));
end

%% =====================================================================
function s = num(v)
% Two digits above 10, one decimal below, as in the tables.
    if v >= 9.95, s = sprintf('%.0f', v); else, s = sprintf('%.1f', v); end
end

function w = waves(e, gap)
% Same grouping as test_05_impactTable.
    w = struct('side', {}, 't0', {}, 't1', {});
    for i = 1:numel(e)
        s = e(i).face(end-2:end);
        if isempty(w) || ~strcmp(w(end).side, s) || e(i).t_start - w(end).t1 > gap
            w(end+1) = struct('side', s, 't0', e(i).t_start, 't1', e(i).t_end); %#ok<AGROW>
        end
        w(end).t1 = max(w(end).t1, e(i).t_end);
    end
end

function I = node_impulse(cf, T)
    t = cf.t(:)'; dt = t(2) - t(1);
    I = dt * full(sum(cf.F(:, t <= T + 1e-12), 2));
end
