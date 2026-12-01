%% =====================================================================
%  SIM5 BAR CHARTS - IR vs IR+SC against n_cc, reference Rubin phi 500
%
%  Grouped bars, one group per n_cc: IR and IR+SC at phi = 500 (dark) and
%  phi = 1000 (light). MT, which has no interface reduction, is the dotted
%  line. Three panels:
%    (a) GRE over the first wave of impacts, 0-2 us (log scale)
%    (b) tracking time: how long the ROM stays within 1 % of the reference
%    (c) online cost
%  Reads summary_windows.csv written by test_05_sim5Summary.
%  Output: Sim5_bars.{pdf,png} in the same folder.
% =====================================================================
clear; close all; clc;

here = fileparts(mfilename('fullpath'));
pp   = fullfile(here, 'results', 'Sim_5', 'PP_ref_RubinGA_Phi500_Q5_K0.000643');
R = readtable(fullfile(pp, 'summary_windows.csv'), 'TextType', 'string');

cc = [22 44 87 175 351 702 1405];
series = { 'RubinIRG',   500,  'IR, $\phi = 500$',     [0.922 0.408 0.204]
           'RubinIRG',   1000, 'IR, $\phi = 1000$',    [0.961 0.702 0.600]
           'RubinIRGSC', 500,  'IR+SC, $\phi = 500$',  [0.165 0.471 0.839]
           'RubinIRGSC', 1000, 'IR+SC, $\phi = 1000$', [0.584 0.737 0.918] };
qty = { 'gre_0_2us',   'GRE, 0--2 $\mu$s [\%]',   '(a) error over the first wave of impacts', true
        't_track1_us', 'time within 1 \% [$\mu$s]', '(b) tracking time',                     false
        'cpu_s',       'online CPU time [s]',       '(c) online cost',                       true };
fs = 8;

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 16]);
tl  = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for q = 1:size(qty, 1)
    ax = nexttile(tl); hold(ax, 'on');
    Y = nan(numel(cc), size(series, 1));
    for s = 1:size(series, 1)
        r = R(R.method == series{s, 1} & R.phi == series{s, 2}, :);
        [ok, loc] = ismember(cc, r.n_cc);
        Y(ok, s) = r.(qty{q, 1})(loc(ok));
    end
    b = bar(ax, Y, 'grouped', 'BarWidth', 0.85, 'EdgeColor', 'none');
    for s = 1:size(series, 1)
        b(s).FaceColor = series{s, 4};
        b(s).DisplayName = series{s, 3};
    end
    % MT has no interface reduction: one level per phi, drawn across.
    mt = R(R.method == "MT", :);
    for i = 1:height(mt)
        yline(ax, mt.(qty{q, 1})(i), ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.1, ...
            'HandleVisibility', 'off');
    end
    plot(ax, NaN, NaN, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.1, ...
        'DisplayName', 'MT, $\phi = 500, 1000$');
    if qty{q, 4}, set(ax, 'YScale', 'log'); end
    if q == 1, ylim(ax, [0.02 2]); end
    if q == 2, ylim(ax, [0 4.5]); end
    if q == 3
        h_ref = yline(ax, 151841, '--', 'Color', [0.1 0.1 0.1], 'LineWidth', 1.0, ...
            'DisplayName', 'reference, Rubin $\phi = 500$ full interface (151841 s)');
        ylim(ax, [100 3e5]);
    end
    set(ax, 'XTick', 1:numel(cc), 'XTickLabel', string(cc), 'FontSize', fs, ...
        'TickLabelInterpreter', 'latex', 'Box', 'on', 'YGrid', 'on', 'GridAlpha', 0.15, ...
        'Layer', 'top', 'LineWidth', 0.6);
    xlim(ax, [0.4 numel(cc) + 0.6]);
    ylabel(ax, qty{q, 2}, 'Interpreter', 'latex');
    title(ax, qty{q, 3}, 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    if q == 3, xlabel(ax, 'Interface modes $n_\mathrm{cc}$ (of 11240)', 'Interpreter', 'latex'); end
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
    if q == 1
        lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs - 1, 'Box', 'off', ...
            'Orientation', 'horizontal', 'NumColumns', 3);
        lg.Layout.Tile = 'north';
    elseif q == 3
        legend(ax, h_ref, 'Interpreter', 'latex', 'FontSize', fs - 1, 'Box', 'off', ...
            'Location', 'northwest');
    end
end
exportgraphics(fig, fullfile(pp, 'Sim5_bars.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(pp, 'Sim5_bars.pdf'), 'ContentType', 'vector');
fprintf('Saved %s\n', fullfile(pp, 'Sim5_bars.png'));
