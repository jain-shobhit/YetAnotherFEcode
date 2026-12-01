%% =====================================================================
%  CMS + INTERFACE REDUCTION FIGURE - 3D accelerometer, coarse mesh
%
%  camp3D_cms_ir   camp3D_cms_2row (left) and camp3D_ir (right) side by
%                  side, one shared legend:
%                    columns 1-2  MT / RM against m, D (Sim 1) and U (Sim 2)
%                    columns 3-4  RM-IR / RM-IR-SC against n_L at m*
%                    top          tracking time within 1 % (full bars) and
%                                 10 % (light bars behind them)
%                    bottom       GRE on a short (dashed, open markers) and a
%                                 long (solid, filled markers) window T_w
%
%  Read from camp3D_cms_2row_data.mat (test_05_cmsFigure) and
%  camp3D_ir_data.mat (test_05_irFigure).
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
out_dir = fullfile(test_root, 'figures');
C = load(fullfile(out_dir, 'camp3D_cms_2row_data.mat'), 'D', 'cfgs', 'methods');
R = load(fullfile(out_dir, 'camp3D_ir_data.mat'), 'S', 'cfgs', 'n_cc');
out_name = 'camp3D_cms_ir';
names = {'D, $10^6$ g', 'U, $3\cdot10^5$ g'};
col = struct('MT', [0.165 0.471 0.839], 'Rubin', [0.106 0.686 0.478]);
mk  = struct('MT', '^', 'Rubin', 'o');
c_ir  = [0.70 0.20 0.50];           % RM-IR
c_sc  = [0.10 0.20 0.50];           % RM-IR-SC
c_rm  = col.Rubin;                  % RM, full interface (reference lines)
tint  = @(c) 0.35 * c + 0.65;
fs = 8;
panel = 'abcdefgh';
nk = numel(names);

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 9.4]);
tl = tiledlayout(fig, 21, 2 * nk, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:nk
    %% --- CMS: columns 1-2 ---------------------------------------------
    D = C.D(k); m_list = C.cfgs(k).m_list; xm = 1:numel(m_list);
    ax = nexttile(tl, k, [10 1]); hold(ax, 'on');
    b10 = bar(ax, xm, squeeze(D.track(2, :, :)), 0.8, 'EdgeColor', 'none');
    bh  = bar(ax, xm, squeeze(D.track(1, :, :)), 0.8, 'EdgeColor', 'none');
    for j = 1:numel(C.methods)
        c = col.(C.methods{j});
        b10(j).FaceColor = tint(c); bh(j).FaceColor = c;
    end
    yline(ax, D.t_end, '-', 'Color', 'k', 'LineWidth', 1.0);
    ylim(ax, [0 1.08 * D.t_end]);
    style(ax, fs, m_list); xlabel(ax, '$m$', 'Interpreter', 'latex');
    head(ax, {sprintf('(%s) %s', panel(k), names{k}), 'MT and RM'}, fs);
    if k == 1, ylabel(ax, 'tracking time [$\mu$s]', 'Interpreter', 'latex'); ax_leg = ax; bh_cms = bh; end

    ax = nexttile(tl, 11 * 2 * nk + k, [10 1]); hold(ax, 'on');
    for j = 1:numel(C.methods)
        c = col.(C.methods{j});
        for w = 1:2
            plot(ax, xm, max(D.gre(w, :, j), 1e-3), ternary(w == 1, '--', '-'), 'Color', c, 'LineWidth', 1.1, ...
                'Marker', mk.(C.methods{j}), 'MarkerSize', 4, 'MarkerFaceColor', ternary(w == 1, 'w', c));
        end
    end
    gre_axes(ax, fs, m_list, '$m$');
    head(ax, {sprintf('(%s) $T_w = %g$ / $%g\\,\\mu$s', panel(2 * nk + k), 1e6 * C.cfgs(k).T_w), ...
        sprintf('%d / %d impacts', D.n_imp)}, fs);
    if k == 1, ylabel(ax, 'GRE on $T_w$ [\%]', 'Interpreter', 'latex'); end

    %% --- IR: columns 3-4 ----------------------------------------------
    s = R.S(k); n_cc = R.n_cc; xn = 1:numel(n_cc);
    ax = nexttile(tl, nk + k, [10 1]); hold(ax, 'on');
    b10 = bar(ax, xn, [s.IR.T10; s.SC.T10]', 0.8, 'EdgeColor', 'none');
    b10(1).FaceColor = tint(c_ir); b10(2).FaceColor = tint(c_sc);
    bh = bar(ax, xn, [s.IR.T1; s.SC.T1]', 0.8, 'EdgeColor', 'none');
    bh(1).FaceColor = c_ir; bh(2).FaceColor = c_sc;
    yline(ax, s.t_end, '-', 'Color', 'k', 'LineWidth', 1.0);
    yline(ax, s.base.T10, '--', 'Color', tint(c_rm), 'LineWidth', 1.1);
    yline(ax, s.base.T1,  '--', 'Color', c_rm, 'LineWidth', 1.1);
    ylim(ax, [0 1.08 * s.t_end]);
    style(ax, fs, n_cc); xlabel(ax, '$n_L$', 'Interpreter', 'latex');
    head(ax, {sprintf('(%s) %s', panel(nk + k), names{k}), sprintf('RM, $m^* = %d$', R.cfgs(k).m_star)}, fs);
    if k == 1, bh_ir = bh; end

    ax = nexttile(tl, 11 * 2 * nk + nk + k, [10 1]); hold(ax, 'on');
    for w = 1:2
        ls = ternary(w == 1, '--', '-');
        yline(ax, max(s.base.gre(w), 1e-3), ls, 'Color', c_rm, 'LineWidth', 1.1);
        for v = {'IR', c_ir; 'SC', c_sc}'
            plot(ax, xn, max(s.(v{1}).gre(w, :), 1e-3), ls, 'Color', v{2}, 'LineWidth', 1.1, ...
                'Marker', 'o', 'MarkerSize', 4, 'MarkerFaceColor', ternary(w == 1, 'w', v{2}));
        end
    end
    gre_axes(ax, fs, n_cc, '$n_L$');
    if k == 1, ax_gre = ax; end
    head(ax, {sprintf('(%s) $T_w = %g$ / $%g\\,\\mu$s', panel(3 * nk + k), 1e6 * R.cfgs(k).T_w), ...
        sprintf('%d / %d impacts', D.n_imp)}, fs);
end
gc = [0.3 0.3 0.3];
h = [bh_cms(1) bh_cms(2) bh_ir(1) bh_ir(2)];
h(5) = plot(ax_leg, NaN, NaN, '--', 'Color', c_rm, 'LineWidth', 1.1);
h(6) = plot(ax_leg, NaN, NaN, '--', 'Color', tint(c_rm), 'LineWidth', 1.1);
h(7) = patch(ax_leg, NaN, NaN, gc, 'EdgeColor', 'none');
h(8) = patch(ax_leg, NaN, NaN, tint(gc), 'EdgeColor', 'none');
h(9) = plot(ax_leg, NaN, NaN, '-', 'Color', 'k', 'LineWidth', 1.0);
lg = legend(ax_leg, h(1:9), {'MT', 'RM', 'RM-IR', 'RM-IR-SC', 'RM, 1\,\%', 'RM, 10\,\%', ...
    'within 1\,\% (dark)', 'within 10\,\% (light)', 'end of the run'}, ...
    'Interpreter', 'latex', 'FontSize', fs - 1, 'Orientation', 'horizontal', 'Box', 'off', 'NumColumns', 5);
lg.Layout.Tile = 'north';
% GRE legend: the two windows, and the RM with the full interface on each of them
g(1) = plot(ax_gre, NaN, NaN, '--o', 'Color', gc, 'LineWidth', 1.1, 'MarkerFaceColor', 'w', 'MarkerSize', 4);
g(2) = plot(ax_gre, NaN, NaN, '-o', 'Color', gc, 'LineWidth', 1.1, 'MarkerFaceColor', gc, 'MarkerSize', 4);
g(3) = plot(ax_gre, NaN, NaN, '--', 'Color', c_rm, 'LineWidth', 1.1);
g(4) = plot(ax_gre, NaN, NaN, '-', 'Color', c_rm, 'LineWidth', 1.1);
lg2 = legend(ax_gre, g, {'GRE, short $T_w$', 'GRE, long $T_w$', 'RM, short $T_w$', 'RM, long $T_w$'}, ...
    'Interpreter', 'latex', 'FontSize', fs - 1, 'Orientation', 'horizontal', 'Box', 'off', 'NumColumns', 4, 'Units', 'normalized');
ax_sp = nexttile(tl, 10 * 2 * nk + 1, [1 2 * nk]); axis(ax_sp, 'off');          % empty strip between the two rows
drawnow;
lg2.Units = 'normalized'; ax_gre.Units = 'normalized'; ax_leg.Units = 'normalized';
y_lo = ax_gre.Position(2) + ax_gre.Position(4) + ax_gre.TightInset(4);     % top of the titles of the lower row
y_hi = ax_leg.Position(2) - ax_leg.TightInset(2);                           % bottom of the x labels of the upper row
lp = lg2.Position; lg2.Position = [0.5 - lp(3) / 2, y_hi - 0.60 * (y_hi - y_lo) - lp(4) / 2, lp(3), lp(4)];   % GRE legend between the rows: it refers to the plots below, closer to them
exportgraphics(fig, fullfile(out_dir, [out_name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, [out_name '.png']), 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', fullfile(out_dir, out_name));

%% =====================================================================
function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end

function head(ax, txt, fs)
    title(ax, txt, 'Interpreter', 'latex', 'FontSize', fs - 1, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
end

function gre_axes(ax, fs, x, xl)
    set(ax, 'YScale', 'log', 'YTick', 10.^(-3:1:2), 'YMinorGrid', 'off', 'YMinorTick', 'off');
    ylim(ax, [1e-3 1e2]);
    xlabel(ax, xl, 'Interpreter', 'latex');
    style(ax, fs, x);
end

function style(ax, fs, x)
    set(ax, 'XTick', 1:numel(x), 'XTickLabel', arrayfun(@num2str, x, 'UniformOutput', false), ...
        'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', 'LineWidth', 0.6, ...
        'YGrid', 'on', 'GridAlpha', 0.12, 'XTickLabelRotation', 0);
    xlim(ax, [0.5 numel(x) + 0.5]);
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
end
