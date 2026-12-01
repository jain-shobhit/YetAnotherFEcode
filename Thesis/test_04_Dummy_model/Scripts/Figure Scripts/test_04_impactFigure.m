%% =====================================================================
%  IMPACT ERROR FIGURE - Section "Two-Dimensional Structures"
%
%  val_2d_impact_map   the impact-error tables as heat maps, one per mesh
%                      (V1 above, V2 below): one row per ROM, one column per
%                      quantity and shock direction (impulse I and duration D
%                      of the first and second impact, median duration over
%                      the run). Colour = |error| on a log scale, the signed
%                      error in percent written in each cell.
%
%  Read from impact_errors.csv written by test_04_impactErrors.m. Folders as
%  in the CMS and IR figures: V2 at 0 deg with the ROMs at h = 0.125 ns, V2 at
%  45 deg with m* = 50. m* of CB and RM is the one of their IR-SC runs.
%  Mesh names follow the thesis: V1 = DummyStructureAbaqus_V4, V2 = _V5.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
res_dir = fullfile(test_root, 'results', 'THESIS');
out_dir = fullfile(test_root, 'figures');
out_name = 'val_2d_impact_map';

meshes = struct( ...
    'name',    {'V1', 'V2'}, ...
    'folders', {{'Campaign2D_B15F_V4_dir000', 'Campaign2D_B15F_V4_dir045'}, ...
                {'Campaign2D_B15F_V5_dir000_h0125', 'Campaign2D_B15F_V5_dir045_m50'}}, ...
    'n_L',     {[4 8], [8 32]});
dirs  = {'$0^\circ$', '$45^\circ$'};
cols  = {'I1_pct', 'D1_pct', 'I2_pct', 'D2_pct', 'Dmed_pct'};
clbl  = {'$I_1$', '$D_1$', '$I_2$', '$D_2$', '$\tilde{D}$'};
mname = struct('CB', 'CB', 'Rubin', 'RM');
e_lim = [0.1 30];                   % colour range of |error| [%]
fs = 8;
panel = 'ab';
% white -> sand -> orange -> dark red
cmap = interp1([0 0.35 0.7 1], [1 1 1; 0.98 0.86 0.60; 0.93 0.47 0.22; 0.55 0.05 0.10], linspace(0, 1, 256));

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 17]);
tl = tiledlayout(fig, numel(meshes), 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:numel(meshes)
    M = meshes(k);
    T = cellfun(@(f) readtable(fullfile(res_dir, f, 'impact_errors.csv'), 'TextType', 'string'), ...
        M.folders, 'UniformOutput', false);
    ms = struct();
    for b = {'CB', 'Rubin'}
        ms.(b{1}) = cellfun(@(t) t.phi(find(t.method == b{1} + "IRGSC", 1)), T);
    end
    % rows: label and the (method, phi, n_L) of each direction
    rows = {'MT, $m = 300$', {'MT', [300 300], 0}};
    rows(end+1, :) = {'CB, $m^*$', {'CB', ms.CB, 0}};
    rows(end+1, :) = {'RM, $m^*$', {'Rubin', ms.Rubin, 0}};
    for n = M.n_L
        for b = {'CB', 'Rubin'}
            rows(end+1, :) = {sprintf('%s-IR, $n_L = %d$', mname.(b{1}), n), {[b{1} 'IRG'], ms.(b{1}), n}}; %#ok<SAGROW>
            rows(end+1, :) = {sprintf('%s-IR-SC, $n_L = %d$', mname.(b{1}), n), {[b{1} 'IRGSC'], ms.(b{1}), n}}; %#ok<SAGROW>
        end
    end
    E = nan(size(rows, 1), numel(cols) * numel(T));
    for r = 1:size(rows, 1)
        q = rows{r, 2};
        for d = 1:numel(T)
            t = T{d};
            i = find(t.method == q{1} & t.phi == q{2}(d) & t.n_cc == q{3}, 1);
            for c = 1:numel(cols)
                E(r, (d - 1) * numel(cols) + c) = t.(cols{c})(i);
            end
        end
    end

    ax = nexttile(tl); hold(ax, 'on');
    imagesc(ax, log10(min(max(abs(E), e_lim(1)), e_lim(2))));
    colormap(ax, cmap); clim(ax, log10(e_lim));
    for r = 1:size(E, 1)
        for c = 1:size(E, 2)
            txtc = ternary(abs(E(r, c)) > 6, 'w', [0.1 0.1 0.1]);
            text(ax, c, r, fmt(E(r, c)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'Interpreter', 'latex', 'FontSize', fs - 0.5, 'Color', txtc);
        end
    end
    % separators: directions (vertical), model groups (horizontal)
    nc = numel(cols); nr = size(E, 1);
    plot(ax, (nc + 0.5) * [1 1], [0.5 nr + 0.5], '-', 'Color', 'w', 'LineWidth', 3);
    for y = [3, 3 + 4 * (1:numel(M.n_L) - 1)] + 0.5
        plot(ax, [0.5 2 * nc + 0.5], [y y], '-', 'Color', 'w', 'LineWidth', 2);
    end
    for d = 1:numel(T)
        text(ax, (d - 1) * nc + (nc + 1) / 2, nr + 0.6, ['shock along ' dirs{d}], 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', 'Interpreter', 'latex', 'FontSize', fs);
    end
    set(ax, 'YDir', 'reverse', 'XAxisLocation', 'top', 'XTick', 1:2 * nc, 'XTickLabel', [clbl clbl], ...
        'YTick', 1:nr, 'YTickLabel', rows(:, 1), 'TickLabelInterpreter', 'latex', 'FontSize', fs, ...
        'TickLength', [0 0], 'Box', 'off', 'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15]);
    xlim(ax, [0.5 2 * nc + 0.5]); ylim(ax, [0.5 nr + 0.5]);
    drawnow; ax.XRuler.Axle.Visible = 'off'; ax.YRuler.Axle.Visible = 'off';
    title(ax, sprintf('(%s) %s, $m^*$: CB %d / %d, RM %d / %d', panel(k), M.name, ms.CB, ms.Rubin), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
    fprintf('%s: %d ROMs, m* CB %s RM %s\n', M.name, nr, mat2str(ms.CB), mat2str(ms.Rubin));
end
cb = colorbar(ax, 'Ticks', log10([0.1 0.3 1 3 10 30]), 'TickLabels', {'$\le 0.1$', '0.3', '1', '3', '10', '$\ge 30$'}, ...
    'TickLabelInterpreter', 'latex', 'FontSize', fs);
cb.Layout.Tile = 'south';
cb.Label.Interpreter = 'latex'; cb.Label.String = '$|$error$|$ relative to the FOM [\%]';
exportgraphics(fig, fullfile(out_dir, [out_name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, [out_name '.png']), 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', fullfile(out_dir, out_name));

%% =====================================================================
function s = fmt(x)
% As in test_04_impactTables: one decimal below 10 %, none above.
    if isnan(x), s = '--'; elseif abs(x) < 0.05, s = '0.0';
    elseif abs(x) < 10, s = sprintf('%+.1f', x); else, s = sprintf('%+.0f', x); end
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
