%% =====================================================================
%  IMPULSE MAPS - 3D accelerometer, cases D, U (coarse) and F (fine)
%
%  Companion of test_05_impulseNodes: the impulse per node over the short window
%  T_s of camp3D_impact_table (2, 6 and 3 us) drawn where the nodes are, one stop
%  face per row (the four stops of the side hit first, which carry the first
%  impact), the reference and the ROMs in the columns, one logarithmic colour
%  scale for the whole figure. The face is drawn in its own x-y coordinates,
%  shifted to start at 0, and the nodal values are interpolated linearly on a
%  Delaunay triangulation of the face nodes (on the coarse mesh the nodes are
%  also marked). Values below 1e-3 of the largest reference node take the
%  bottom colour.
%
%  Window, reference and e_I as in test_05_impulseNodes and in the table: the
%  e_I in the titles is over all the contact nodes, not only the stops drawn.
%  Writes figures/camp3D_eI_maps_{D,U}.pdf/.png and campFine_eI_maps.pdf/.png.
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
    'out',  {'camp3D_eI_maps_D', 'camp3D_eI_maps_U', 'campFine_eI_maps'}, ...
    'dir',  {'Campaign3D_Sim1_h025', 'Campaign3D_Sim2_h025', 'CampaignFine_F1'}, ...
    'ref',  {fom, fom, 'ROM_RubinGA_Phi500_Q5_K0.000643.mat'}, ...
    'refname', {'FOM', 'FOM', 'RM, $m = 500$'}, ...
    'k',    {'0.003125', '0.003125', '0.000643'}, ...
    'm',    {1000, 200, 500}, ...
    'n_L',  {64, 64, 87}, ...
    'T_s',  {2e-6, 6e-6, 3e-6}, ...
    'marks', {true, true, false});
gap_merge = 100e-9;                 % as in test_05_impactTable
gap_wave  = 500e-9;
to_pNs = 1e6;                       % forces in uN (MPa * um^2): uN s -> pN s
fs = 8;

for C = cases
    d = fullfile(res, C.dir);
    R0 = load(fullfile(d, C.ref), 'contact_force', 'Interfaces');
    cf0 = R0.contact_force;
    w0 = waves(contact_impacts(cf0, gap_merge), gap_wave);
    faces = find(endsWith(cf0.labels, w0(1).side));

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
    rows_all = cell2mat(cellfun(@(q) q(:), cf0.rows(faces), 'UniformOutput', false)');
    hi = max(cellfun(@(v) max(v(rows_all)), I));
    lo = 1e-3 * max(I{1}(rows_all));

    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17 10], 'Visible', 'off');
    tl = tiledlayout(fig, numel(faces), 4, 'TileSpacing', 'tight', 'Padding', 'compact');
    fprintf('\n=== %s: %s stops (hit first), first %g us\n', C.tag, w0(1).side, 1e6 * C.T_s);
    for a = 1:numel(faces)
        f = faces(a);
        lbl = cf0.labels{f};
        s = R0.Interfaces.(lbl);
        assert(isequal(cf0.rows{f}(:), s.rom_idx(:)), 'rows of %s do not follow Interfaces.', lbl);
        x = s.coord_X(:) - min(s.coord_X); y = s.coord_Y(:) - min(s.coord_Y);
        tri = delaunay(x, y);
        r = cf0.rows{f}(:);
        for k = 1:4
            ax = nexttile(tl, (a - 1) * 4 + k); hold(ax, 'on');
            v = log10(max(I{k}(r), lo));
            patch(ax, 'Faces', tri, 'Vertices', [x y], 'FaceVertexCData', v, ...
                'FaceColor', 'interp', 'EdgeColor', 'none');
            if C.marks, plot(ax, x, y, '.', 'Color', [0.15 0.15 0.15], 'MarkerSize', 3); end
            axis(ax, 'equal'); xlim(ax, [0 max(x)]); ylim(ax, [0 max(y)]);
            clim(ax, log10([lo hi]));
            set(ax, 'FontSize', fs - 1, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
                'LineWidth', 0.5, 'XTick', 0:10:20 + 10 * (k == 4), 'YTick', [0 10]);   % no 30 next to the 0 of the next map
            if a < numel(faces), ax.XTickLabel = []; end
            if k > 1, ax.YTickLabel = []; end
            if k == 1
                ylabel(ax, regexprep(lbl, '^stop_([A-D])_(top|bot)$', '$1$_{\\mathrm{$2}}$'), ...
                    'Interpreter', 'latex', 'FontSize', fs);
            end
            if a == 1
                e = 'reference';
                if k > 1
                    e = sprintf('$e_I = %s$\\,\\%%', num(100 * norm(I{k} - I{1}) / norm(I{1})));   % all nodes, as in the table
                end
                title(ax, {sprintf('(%c) %s', 'a' + k - 1, names{k}), e}, 'Interpreter', 'latex', ...
                    'FontSize', fs, 'FontWeight', 'normal');
                ax.TitleHorizontalAlignment = 'left';
            end
        end
        fprintf('  %s: %d nodes, reference max %.0f pN s\n', lbl, numel(r), max(I{1}(r)));
    end
    colormap(fig, parula(256));
    cb = colorbar(ax); cb.Layout.Tile = 'east';
    tk = ceil(log10(lo)):floor(log10(hi));
    cb.Ticks = tk; cb.TickLabels = arrayfun(@(p) sprintf('$10^{%d}$', p), tk, 'UniformOutput', false);
    cb.TickLabelInterpreter = 'latex'; cb.FontSize = fs - 1;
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
