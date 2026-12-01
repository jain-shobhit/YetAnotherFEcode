%% =====================================================================
%  IR vs IR+SC FIGURES - 300 us campaign (beta = 1.5e-10)
%
%  For each configuration (V4/V5 x 0/45 deg), CB and Rubin at their phi* with
%  the interface reduced to n_cc modes, without (IR, solid) and with the
%  static correction (IR+SC, dashed); the dotted line is the same model with
%  the whole interface. Two figures, same layout:
%    irsc_gre_<tag>     GRE over the first quarter of the run (75 us), inside
%                       the predictability horizon of this damping (~240 us)
%    irsc_track_<tag>   how long GRE(t) stays below 1 %
%  Read from summary_full.csv of each folder; the IR+SC displacements must
%  include the static deflection (add_sc_displacement on older folders).
%  Same style as test_04_thesisFigures / test_04_campaignFigures.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

tag = 'B15';
configs = { ['Campaign2D_' tag '_V4_dir000'], 'V4, $0^\circ$'
            ['Campaign2D_' tag '_V4_dir045'], 'V4, $45^\circ$'
            ['Campaign2D_' tag '_V5_dir000'], 'V5, $0^\circ$'
            ['Campaign2D_' tag '_V5_dir045'], 'V5, $45^\circ$' };
out_dir = fullfile(test_root, 'figures');
style.CB    = struct('color', [0.922 0.408 0.204], 'marker', 's', 'size', 6.5);
style.Rubin = struct('color', [0.106 0.686 0.478], 'marker', 'o', 'size', 4.5);
fs = 8;
metrics = { 'gre_win',    'GRE, first 75 $\mu$s [\%]', 'log', ['irsc_gre_' tag]
            't_track_us', 'time within 1 \% [$\mu$s]', 'lin', ['irsc_track_' tag] };
panel = 'abcd';

T = cell(4, 1);
for k = 1:4
    T{k} = readtable(fullfile(test_root, 'results', configs{k, 1}, 'summary_full.csv'), ...
        'TextType', 'string');
end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

for im = 1:size(metrics, 1)
    col = metrics{im, 1};
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 11.5]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:4
        ax = nexttile(tl); hold(ax, 'on');
        names = {};
        for m = ["CB", "Rubin"]
            s = style.(m);
            sc = T{k}(T{k}.method == m + "IRGSC", :);
            if isempty(sc), continue; end
            phi = sc.phi(1);
            base = T{k}(T{k}.method == m & T{k}.n_cc == 0 & T{k}.phi == phi, :);
            yline(ax, base.(col), ':', 'Color', s.color, 'LineWidth', 1.0, 'HandleVisibility', 'off');
            r = sortrows(T{k}(T{k}.method == m + "IRG" & T{k}.phi == phi, :), 'n_cc');
            plot(ax, r.n_cc, r.(col), '-', 'Color', s.color, 'LineWidth', 1.2, 'Marker', s.marker, ...
                'MarkerSize', s.size, 'MarkerFaceColor', s.color, 'DisplayName', sprintf('%s IR', m));
            r = sortrows(sc, 'n_cc');
            plot(ax, r.n_cc, r.(col), '--', 'Color', s.color, 'LineWidth', 1.2, 'Marker', s.marker, ...
                'MarkerSize', s.size, 'MarkerFaceColor', 'w', 'DisplayName', sprintf('%s IR+SC', m));
            names{end+1} = sprintf('%s $\\phi^*=%d$', m, phi); %#ok<SAGROW>
        end
        cc = unique(T{k}.n_cc(T{k}.n_cc > 0));
        set(ax, 'XScale', 'log', 'XTick', cc, 'XMinorTick', 'off', 'XMinorGrid', 'off');
        xlim(ax, [cc(1) / 1.3, cc(end) * 1.3]);
        if strcmp(metrics{im, 3}, 'log')
            set(ax, 'YScale', 'log'); ylim(ax, [1e-2 1e2]);
        else
            ylim(ax, [0 130]);
        end
        title(ax, sprintf('(%s) %s: %s', panel(k), configs{k, 2}, strjoin(names, ', ')), ...
            'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        if k > 2, xlabel(ax, 'Interface modes $n_\mathrm{cc}$', 'Interpreter', 'latex'); end
        if mod(k, 2) == 1, ylabel(ax, metrics{im, 2}, 'Interpreter', 'latex'); end
        set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
            'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
        if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
        if k == 1
            plot(ax, NaN, NaN, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0, 'DisplayName', 'full interface');
            lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
                'Box', 'off', 'NumColumns', 5);
            lg.Layout.Tile = 'north';
        end
    end
    base_name = fullfile(out_dir, metrics{im, 4});
    exportgraphics(fig, [base_name '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [base_name '.png'], 'Resolution', 300);
    fprintf('  %s.{pdf,png}\n', base_name);
end
