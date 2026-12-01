%% =====================================================================
%  INTERFACE REDUCTION SUMMARY - Section "Two-Dimensional Structures"
%
%  val_2d_ir_summary   one column per configuration, one row per method (CB,
%                      RM at their m*): tracking time against n_L for IR
%                      and IR-SC, within 1 % (full bars) and 10 % (light
%                      bars behind them). CB in olive (IR) and petrol
%                      (IR-SC), RM in purple (IR) and blue (IR-SC). The dashed
%                      grey lines are the full-interface CMS at m*, dark for
%                      1 %, light for 10 %.
%
%  The n_L ticks are those of each configuration (V1: 4, 8, 13; V2: 8, 16, 32,
%  64, 106), as in val_2d_ir.
%  Read from val_2d_ir_data_<cfg>.mat, written by test_04_irFigure.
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
c_cms = {[0.922 0.408 0.204], [0.106 0.686 0.478]};   % full-interface CB, RM
tint = @(c) 0.35 * c + 0.65;
fs = 8;
panel = 'abcdefgh';

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 9]);
tl = tiledlayout(fig, 2, numel(tags), 'TileSpacing', 'compact', 'Padding', 'compact');
bh_leg = gobjects(2, numel(methods)); axt = gobjects(0);
for j = 1:numel(methods)
    for t = 1:numel(tags)
        L = load(fullfile(fig_dir, ['val_2d_ir_data_' tags{t} '.mat']), 'S');
        s = L.S.(methods{j}); x = 1:numel(s.n_L);
        ax = nexttile(tl, (j - 1) * numel(tags) + t); hold(ax, 'on'); axt(end+1) = ax; %#ok<SAGROW>
        % 10 % band (light) behind the 1 % band (full colour)
        b10 = bar(ax, x, [s.IR.T10; s.SC.T10]', 0.8, 'EdgeColor', 'none');
        b10(1).FaceColor = tint(c_ir{j}); b10(2).FaceColor = tint(c_sc{j});
        bh = bar(ax, x, [s.IR.T1; s.SC.T1]', 0.8, 'EdgeColor', 'none');
        bh(1).FaceColor = c_ir{j}; bh(2).FaceColor = c_sc{j};
        yline(ax, s.base.T10, '--', 'Color', tint(c_cms{j}), 'LineWidth', 1.1);
        yline(ax, s.base.T1,  '--', 'Color', c_cms{j}, 'LineWidth', 1.1);
        set(ax, 'XTick', x, 'XTickLabel', arrayfun(@num2str, s.n_L, 'UniformOutput', false), ...
            'FontSize', fs, 'TickLabelInterpreter', 'latex', ...
            'Box', 'on', 'Layer', 'top', 'LineWidth', 0.6, 'YGrid', 'on', 'GridAlpha', 0.12);
        xlim(ax, [0.5 numel(x) + 0.5]);
        ylim(ax, [0 1.1 * max([s.IR.T10 s.SC.T10 s.base.T10])]);
        title(ax, sprintf('(%s) %s, %s, $m^* = %d$', panel((j - 1) * numel(tags) + t), names{t}, mlabel{j}, s.phi), ...
            'Interpreter', 'latex', 'FontSize', fs - 1, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        if j == 2, xlabel(ax, '$n_L$', 'Interpreter', 'latex'); end
        if t == 1, ylabel(ax, 'tracking time [$\mu$s]', 'Interpreter', 'latex'); end
        if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
        if t == 1, bh_leg(:, j) = bh(:); end
        if j == 1 && t == 1, ax_leg = ax; end
    end
end
yl = cell2mat(arrayfun(@(a) ylim(a), axt(:), 'UniformOutput', false));
set(axt, 'YLim', [0 max(yl(:, 2))]);      % same scale in all the panels
gc = [0.3 0.3 0.3];
h = bh_leg(:)';                     % CB-IR, CB-IR-SC, RM-IR, RM-IR-SC
h(5) = patch(ax_leg, NaN, NaN, gc, 'EdgeColor', 'none');
h(6) = patch(ax_leg, NaN, NaN, tint(gc), 'EdgeColor', 'none');
h(7) = plot(ax_leg, NaN, NaN, '--', 'Color', c_cms{1}, 'LineWidth', 1.1);
h(8) = plot(ax_leg, NaN, NaN, '--', 'Color', tint(c_cms{1}), 'LineWidth', 1.1);
h(9) = plot(ax_leg, NaN, NaN, '--', 'Color', c_cms{2}, 'LineWidth', 1.1);
h(10) = plot(ax_leg, NaN, NaN, '--', 'Color', tint(c_cms{2}), 'LineWidth', 1.1);
h = h([1 2 3 4 5 6 7 8 9 10]);
lg = legend(ax_leg, h, {'CB-IR', 'CB-IR-SC', 'RM-IR', 'RM-IR-SC', 'within 1\,\% (dark)', 'within 10\,\% (light)', ...
    'CB, 1\,\%', 'CB, 10\,\%', 'RM, 1\,\%', 'RM, 10\,\%'}, 'Interpreter', 'latex', 'FontSize', fs - 1, ...
    'Orientation', 'horizontal', 'Box', 'off', 'NumColumns', 5);
lg.Layout.Tile = 'north';
base = fullfile(fig_dir, 'val_2d_ir_summary');
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [base '.png'], 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', base);
