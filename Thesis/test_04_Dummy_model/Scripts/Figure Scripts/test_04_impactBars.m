%% =====================================================================
%  IMPACT ERROR BARS - V2 impact table of the thesis as a bar chart
%
%  val_2d_impact_bars   one panel per shock direction (0 deg above, 45 deg
%                       below), one group of bars per ROM, one bar per
%                       quantity: impulse I and duration D of the first and
%                       second impact, median duration over the run. Bar
%                       height = |error| relative to the FOM on a log axis;
%                       the cells at 0.0 of the table have no bar.
%
%  The values are those of the V2 table of the thesis (signed errors in
%  percent, as rounded there): V2 at 0 deg with the ROMs at h = 0.125 ns,
%  m* = 200; V2 at 45 deg with m* = 50.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
out_dir = fullfile(test_root, 'figures');
out_name = 'val_2d_impact_bars';

roms = {'MT, $m = 300$', 'CB, $m^*$', 'RM, $m^*$', ...
        'CB-IR', 'CB-IR-SC', 'RM-IR', 'RM-IR-SC', ...
        'CB-IR', 'CB-IR-SC', 'RM-IR', 'RM-IR-SC'};
groups = {[1 3], 'full interface'; [4 7], '$n_L = 8$'; [8 11], '$n_L = 32$'};
% columns: I1 D1 I2 D2 Dmed, 0 deg then 45 deg
E = [ +2.4  -7.6 -11   -28   -24     -0.8 -27   -0.9 -26   -28
      +2.3  -0.1  -0.4  -0.1  +5.1    0.0   0.0  0.0  -0.2  +0.6
      -0.2  -0.1  -0.2   0.0  +1.5    0.0   0.0  0.0  -0.1  -0.5
      +2.2  -5.0  -8.5 -22   -20     -0.6 -24   -1.1 -21   -23
      -0.3  -0.2  -0.6  -0.2  +0.8    0.0  +0.6 +0.1  +0.2  -0.7
      +2.4  -4.2  -8.2 -22   -19     -0.5 -24   -1.0 -22   -22
      -0.1   0.0  -0.2  -0.1  +0.6   +0.1  -0.3 +0.1  -0.2  -2.7
      -0.2  -0.2  -0.6  -1.7  -1.4   -0.1  -3.1 -0.1  -1.6  -4.2
      -0.2  -0.2  -0.7  -0.2  -0.4    0.0   0.0  0.0  -0.2  -0.2
       0.0  -0.2  -0.3  -1.7  -1.6   -0.1  -3.0 -0.1  -1.5  -3.0
      -0.1  -0.1  -0.2   0.0  +0.2    0.0   0.0  0.0   0.0  +0.1];
dirs = {'(a) shock along $0^\circ$, $m^* = 200$', '(b) shock along $45^\circ$, $m^* = 50$'};
qlbl = {'$I_1$, 1st impulse', '$D_1$, 1st duration', '$I_2$, 2nd impulse', ...
        '$D_2$, 2nd duration', '$\tilde{D}$, median duration'};
qcol = [0.13 0.35 0.65; 0.85 0.40 0.10; 0.50 0.68 0.90; 0.96 0.72 0.45; 0.35 0.35 0.35];
y_lim = [0.05 50];
fs = 8;

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 12]);
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nq = numel(qlbl); x = 1:numel(roms);
for d = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    v = abs(E(:, (d - 1) * nq + (1:nq)));
    v(v < y_lim(1)) = NaN;            % 0.0 in the table: no bar
    b = bar(ax, x, v, 0.85, 'EdgeColor', 'none', 'BaseValue', y_lim(1));
    for q = 1:nq, b(q).FaceColor = qcol(q, :); b(q).DisplayName = qlbl{q}; end
    yline(ax, 1, ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    for g = 1:size(groups, 1) - 1      % group separators
        xline(ax, groups{g, 1}(2) + 0.5, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    end
    for g = 1:size(groups, 1)
        text(ax, mean(groups{g, 1}), y_lim(2), groups{g, 2}, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', 'Interpreter', 'latex', 'FontSize', fs);
    end
    set(ax, 'YScale', 'log', 'YTick', [0.1 1 10], 'YTickLabel', {'0.1', '1', '10'}, ...
        'XTick', x, 'XTickLabel', roms, 'XTickLabelRotation', 0, 'TickLabelInterpreter', 'latex', ...
        'FontSize', fs, 'Box', 'on', 'Layer', 'top', 'LineWidth', 0.6, 'YGrid', 'on', 'GridAlpha', 0.12, ...
        'YMinorGrid', 'off', 'YMinorTick', 'off', 'TickLength', [0 0]);
    xlim(ax, [0.5 numel(roms) + 0.5]); ylim(ax, y_lim);
    ylabel(ax, '$|$error$|$ [\%]', 'Interpreter', 'latex');
    title(ax, dirs{d}, 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
    if d == 1, ax_leg = ax; end
end
lg = legend(ax_leg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
    'Box', 'off', 'NumColumns', 5);
lg.Layout.Tile = 'north';
exportgraphics(fig, fullfile(out_dir, [out_name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, [out_name '.png']), 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', fullfile(out_dir, out_name));
