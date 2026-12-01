%% =====================================================================
%  INTERFACE REDUCTION SUMMARY, GRE - Section "Two-Dimensional Structures"
%
%  val_2d_ir_summary_gre   same grid as val_2d_ir_summary (one column per
%                          configuration, one row per method, CB and RM at
%                          their m*): GRE against n_L for IR and IR-SC on a
%                          short (dashed, open markers) and a long (solid,
%                          filled markers) window T_w. The grey lines are the
%                          full-interface CMS at m*, same line style.
%
%  Windows and impact counts as in test_04_cmsFigure (impacts of the FOM that
%  start before each T_w). Read from val_2d_ir_data_<cfg>.mat, written by
%  test_04_irFigure, and from val_2d_cms_2row_h0125_data.mat.
%  Mesh names follow the thesis: V1 = DummyStructureAbaqus_V4, V2 = _V5.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
fig_dir = fullfile(test_root, 'figures');

tags  = {'V1_dir000', 'V1_dir045', 'V2_dir000', 'V2_dir045'};
names = {'V1, $0^\circ$', 'V1, $45^\circ$', 'V2, $0^\circ$', 'V2, $45^\circ$'};
methods = {'CB', 'Rubin'}; mlabel = {'CB', 'RM'};
c_ir = {[0.62 0.66 0.12], [0.70 0.20 0.50]};        % IR: CB, RM
c_sc = {[0.05 0.33 0.42], [0.10 0.20 0.50]};        % IR-SC: CB, RM
c_cms = [0.35 0.35 0.35];           % full-interface CMS
fs = 8;
panel = 'abcdefgh';
CM = load(fullfile(fig_dir, 'val_2d_cms_2row_h0125_data.mat'), 'D');

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 9.5]);
tl = tiledlayout(fig, 2, numel(tags), 'TileSpacing', 'compact', 'Padding', 'compact');
hh = gobjects(1, 4);
for j = 1:numel(methods)
    for t = 1:numel(tags)
        L = load(fullfile(fig_dir, ['val_2d_ir_data_' tags{t} '.mat']), 'S', 'cfgs');
        s = L.S.(methods{j}); x = 1:numel(s.n_L);
        T_w = L.cfgs(t).T_w; n_imp = CM.D(t).n_imp;
        ax = nexttile(tl, (j - 1) * numel(tags) + t); hold(ax, 'on');
        for w = 1:2
            ls = ternary(w == 1, '--', '-');
            yline(ax, max(s.base.gre(w), 1e-3), ls, 'Color', c_cms, 'LineWidth', 0.9);
            for v = {'IR', c_ir{j}, 1; 'SC', c_sc{j}, 2}'
                h = plot(ax, x, max(s.(v{1}).gre(w, :), 1e-3), ls, 'Color', v{2}, 'LineWidth', 1.1, ...
                    'Marker', 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', ternary(w == 1, 'w', v{2}));
                if w == 2 && t == 1, hh(2 * (j - 1) + v{3}) = h; end
            end
        end
        set(ax, 'YScale', 'log', 'YTick', 10.^(-3:1:2), 'YMinorGrid', 'off', 'YMinorTick', 'off', ...
            'XTick', x, 'XTickLabel', arrayfun(@num2str, s.n_L, 'UniformOutput', false), ...
            'FontSize', fs, 'TickLabelInterpreter', 'latex', ...
            'Box', 'on', 'Layer', 'top', 'LineWidth', 0.6, 'YGrid', 'on', 'GridAlpha', 0.12);
        xlim(ax, [0.5 numel(x) + 0.5]); ylim(ax, [1e-3 1e2]);
        title(ax, {sprintf('(%s) %s, %s, $m^* = %d$', panel((j - 1) * numel(tags) + t), names{t}, mlabel{j}, s.phi), ...
            sprintf('$T_w = %g$ / $%g\\,\\mu$s, %d / %d impacts', 1e6 * T_w(1), 1e6 * T_w(2), n_imp(1), n_imp(2))}, ...
            'Interpreter', 'latex', 'FontSize', fs - 1, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        if j == 2, xlabel(ax, '$n_L$', 'Interpreter', 'latex'); end
        if t == 1, ylabel(ax, 'GRE on $T_w$ [\%]', 'Interpreter', 'latex'); end
        if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
        if j == 1 && t == 1, ax_leg = ax; end
    end
end
gc = [0.3 0.3 0.3];
h = hh;                             % CB-IR, CB-IR-SC, RM-IR, RM-IR-SC
h(5) = plot(ax_leg, NaN, NaN, '--o', 'Color', gc, 'MarkerFaceColor', 'w', 'MarkerSize', 4);
h(6) = plot(ax_leg, NaN, NaN, '-o', 'Color', gc, 'MarkerFaceColor', gc, 'MarkerSize', 4);
h(7) = plot(ax_leg, NaN, NaN, '-', 'Color', c_cms, 'LineWidth', 1.1);
lg = legend(ax_leg, h, {'CB-IR', 'CB-IR-SC', 'RM-IR', 'RM-IR-SC', 'GRE, short $T_w$', 'GRE, long $T_w$', ...
    'CMS, full interface'}, 'Interpreter', 'latex', 'FontSize', fs - 1, 'Orientation', 'horizontal', ...
    'Box', 'off', 'NumColumns', 4);
lg.Layout.Tile = 'north';
base = fullfile(fig_dir, 'val_2d_ir_summary_gre');
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [base '.png'], 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', base);

%% =====================================================================
function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
