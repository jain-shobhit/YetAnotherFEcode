%% =====================================================================
%  INTERFACE REDUCTION FIGURE - 3D accelerometer, coarse mesh, h = 0.25 ns
%
%  camp3D_ir   one column per simulation, RM at its m* (Sim1 1000, Sim2 200),
%              IR and IR-SC against n_cc, same style as the 2D figures
%              (test_04_irSummaryFigure, test_04_irFigure):
%                top     tracking time within 1 % (full bars) and 10 %
%                        (light bars behind them); RM with the full interface
%                        as dashed grey lines, dark for 1 %, light for 10 %;
%                        the end of the run as a black line
%                bottom  GRE on a short (dashed, open markers) and a long
%                        (solid, filled markers) window T_w; RM with the full
%                        interface as grey lines with the same line style
%
%  Windows, GRE and tracking time as in test_05_cmsFigure: normal displacement
%  of every contact node; error(t) = ||u_ROM - u_FOM|| / max_t ||u_FOM||.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
cfgs = struct( ...
    'folder', {'Campaign3D_Sim1_h025', 'Campaign3D_Sim2_h025'}, ...
    'name',   {'D, $10^6$ g', 'U, $3\cdot10^5$ g'}, ...
    'm_star', {1000, 200}, ...
    'T_w',    {[2 4] * 1e-6, [6 15] * 1e-6});
out_name = 'camp3D_ir';
n_cc = [16 32 64 128];
tols = [0.01 0.10];
fom_name = 'FOMGA_Q5_K0.003125.mat';
rm_name  = @(m) sprintf('ROM_RubinGA_Phi%03d_Q5_K0.003125.mat', m);
ir_name  = @(tag, m, n) sprintf('ROM_RubinIRG%sGA_Phi%03d_CC%03d_Q5_K0.003125.mat', tag, m, n);
c_ir  = [0.70 0.20 0.50];           % IR
c_sc  = [0.10 0.20 0.50];           % IR-SC
c_cms = [0.35 0.35 0.35];           % RM, full interface
tint  = @(c) 0.35 * c + 0.65;
out_dir = fullfile(test_root, 'figures');
fs = 8;
panel = 'abcd';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% --- Data -------------------------------------------------------------
S = struct();
for k = 1:numel(cfgs)
    d = fullfile(test_root, 'results', 'THESIS', cfgs(k).folder);
    F = load(fullfile(d, fom_name), 't', 'y_contact');
    t = F.t(:)'; Yf = stack_normal(F.y_contact);
    m = cfgs(k).m_star;
    S(k).t_end = 1e6 * t(end);
    S(k).base = metrics(t, Yf, fullfile(d, rm_name(m)), cfgs(k).T_w, tols);
    for v = {'IR', ''; 'SC', 'SC'}'
        q = struct('T1', nan(1, numel(n_cc)), 'T10', nan(1, numel(n_cc)), 'gre', nan(2, numel(n_cc)));
        for i = 1:numel(n_cc)
            r = metrics(t, Yf, fullfile(d, ir_name(v{2}, m, n_cc(i))), cfgs(k).T_w, tols);
            q.T1(i) = r.T1; q.T10(i) = r.T10; q.gre(:, i) = r.gre;
        end
        S(k).(v{1}) = q;
    end
    fprintf('\n== %s, m* = %d (T_w = %s us)\n', cfgs(k).folder, m, mat2str(1e6 * cfgs(k).T_w));
    for v = {'base', 'IR', 'SC'}
        q = S(k).(v{1});
        fprintf('  %-4s T1 %s | T10 %s | GREs %s | GREl %s\n', v{1}, mat2str(round(q.T1, 2)), ...
            mat2str(round(q.T10, 2)), mat2str(round(q.gre(1, :), 3)), mat2str(round(q.gre(2, :), 3)));
    end
end
save(fullfile(out_dir, [out_name '_data.mat']), 'S', 'cfgs', 'n_cc');

%% --- Figure -----------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 12 10]);
tl = tiledlayout(fig, 2, numel(cfgs), 'TileSpacing', 'compact', 'Padding', 'compact');
x = 1:numel(n_cc);
for k = 1:numel(cfgs)
    s = S(k);
    % top: tracking time
    ax = nexttile(tl, k); hold(ax, 'on');
    % 10 % band (light) behind the 1 % band (full colour)
    b10 = bar(ax, x, [s.IR.T10; s.SC.T10]', 0.8, 'EdgeColor', 'none');
    b10(1).FaceColor = tint(c_ir); b10(2).FaceColor = tint(c_sc);
    bh = bar(ax, x, [s.IR.T1; s.SC.T1]', 0.8, 'EdgeColor', 'none');
    bh(1).FaceColor = c_ir; bh(2).FaceColor = c_sc;
    yline(ax, s.t_end, '-', 'Color', 'k', 'LineWidth', 1.0);
    yline(ax, s.base.T10, '--', 'Color', tint(c_cms), 'LineWidth', 1.1);
    yline(ax, s.base.T1,  '--', 'Color', c_cms, 'LineWidth', 1.1);
    ylim(ax, [0 1.08 * s.t_end]);
    title(ax, sprintf('(%s) %s, RM, $m^* = %d$', panel(k), cfgs(k).name, cfgs(k).m_star), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    if k == 1, ylabel(ax, 'tracking time [$\mu$s]', 'Interpreter', 'latex'); ax_leg = ax; bh_leg = bh; end
    style(ax, fs, n_cc);

    % bottom: GRE on two windows
    ax = nexttile(tl, numel(cfgs) + k); hold(ax, 'on');
    for w = 1:2
        ls = ternary(w == 1, '--', '-');
        yline(ax, max(s.base.gre(w), 1e-3), ls, 'Color', c_cms, 'LineWidth', 0.9);
        for v = {'IR', c_ir; 'SC', c_sc}'
            fcol = ternary(w == 1, 'w', v{2});
            plot(ax, x, max(s.(v{1}).gre(w, :), 1e-3), ls, 'Color', v{2}, 'LineWidth', 1.1, ...
                'Marker', 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', fcol);
        end
    end
    set(ax, 'YScale', 'log'); ylim(ax, [1e-3 1e2]); set(ax, 'YTick', 10.^(-3:1:2));
    xlabel(ax, '$n_L$', 'Interpreter', 'latex');
    if k == 1, ylabel(ax, 'GRE on $T_w$ [\%]', 'Interpreter', 'latex'); end
    title(ax, sprintf('(%s) $T_w = %g$ / $%g\\,\\mu$s', panel(numel(cfgs) + k), 1e6 * cfgs(k).T_w), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    style(ax, fs, n_cc);
end
gc = [0.3 0.3 0.3];
h = [bh_leg(1) bh_leg(2)];
h(3) = plot(ax_leg, NaN, NaN, '--', 'Color', c_cms, 'LineWidth', 1.1);
h(4) = patch(ax_leg, NaN, NaN, gc, 'EdgeColor', 'none');
h(5) = patch(ax_leg, NaN, NaN, tint(gc), 'EdgeColor', 'none');
h(6) = plot(ax_leg, NaN, NaN, '-', 'Color', 'k', 'LineWidth', 1.0);
h(7) = plot(ax_leg, NaN, NaN, '--o', 'Color', gc, 'LineWidth', 1.1, 'MarkerFaceColor', 'w', 'MarkerSize', 4.5);
h(8) = plot(ax_leg, NaN, NaN, '-o', 'Color', gc, 'LineWidth', 1.1, 'MarkerFaceColor', gc, 'MarkerSize', 4.5);
lg = legend(ax_leg, h, {'RM-IR', 'RM-IR-SC', 'RM, full interface', 'within 1\,\%', 'within 10\,\%', ...
    'end of the run', 'GRE, short $T_w$', 'GRE, long $T_w$'}, ...
    'Interpreter', 'latex', 'FontSize', fs - 1, 'Orientation', 'horizontal', 'Box', 'off', 'NumColumns', 3);
lg.Layout.Tile = 'north';
exportgraphics(fig, fullfile(out_dir, [out_name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, [out_name '.png']), 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', fullfile(out_dir, out_name));

%% =====================================================================
function r = metrics(t, Yf, file, T_w, tols)
% GRE on each window and tracking time within each tolerance [us].
    R = load(file, 'y_contact');
    Yr = stack_normal(R.y_contact);
    r.gre = nan(numel(T_w), 1);
    for w = 1:numel(T_w)
        keep = t <= T_w(w) + 1e-12;
        r.gre(w) = 100 * norm(Yf(:, keep) - Yr(:, keep), 'fro') / norm(Yf(:, keep), 'fro');
    end
    e = sqrt(sum((Yf - Yr).^2, 1)) / max(sqrt(sum(Yf.^2, 1)));
    tt = nan(1, numel(tols));
    for q = 1:numel(tols)
        n = find(e > tols(q), 1);
        if isempty(n), n = numel(t); end
        tt(q) = 1e6 * t(n);
    end
    r.T1 = tt(1); r.T10 = tt(2);
end

function Y = stack_normal(yc)
    Y = [];
    for f = fieldnames(yc)'
        Y = [Y; yc.(f{1}).normal]; %#ok<AGROW>
    end
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end

function style(ax, fs, n_cc)
    set(ax, 'XTick', 1:numel(n_cc), 'XTickLabel', arrayfun(@num2str, n_cc, 'UniformOutput', false), ...
        'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', 'LineWidth', 0.6, ...
        'YGrid', 'on', 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
    xlim(ax, [0.5 numel(n_cc) + 0.5]);
    ax.TitleHorizontalAlignment = 'left';
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
end
