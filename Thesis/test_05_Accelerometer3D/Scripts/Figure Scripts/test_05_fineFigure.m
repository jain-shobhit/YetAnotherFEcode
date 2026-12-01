%% =====================================================================
%  FINE MESH FIGURE - 3D accelerometer, case F, h = 0.125 ns, 5 us
%
%  camp3D_fine   same style as camp3D_cms_ir (test_05_cmsIrFigure):
%                  left column   RM-IR / RM-IR-SC against n_L at m = 500, MT
%                                m = 500 as dashed lines
%                  right column  MT and RM-IR-SC at n_L = 87 against m: MT does
%                                not converge in m, RM-IR-SC does
%                  top           tracking time within 1 % (full bars) and 10 %
%                                (light bars behind them); the end of the run
%                                in black
%                  bottom        GRE on a short (dashed, open markers) and a
%                                long (solid, filled markers) window T_w
%
%  There is no FOM on this mesh: the reference is RM at m = 500. Metrics as in
%  test_05_cmsFigure: normal displacement of every contact node; error(t) =
%  ||u_ROM - u_RM|| / max_t ||u_RM||. Impacts counted on RM with
%  contact_impacts. A run missing from the folder leaves a gap in the figure.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
d = fullfile(test_root, 'results', 'THESIS', 'CampaignFine_F1');
out_name = 'camp3D_fine';
out_dir = fullfile(test_root, 'figures');
m_star = 500;
n_cc = [22 44 87 175 351 702 1405];
m_list = [200 500 1000 2000];       % MT at 500-2000, RM-IR-SC at 200-1000
n_m = 87;                           % n_L of the study in m
T_w  = [3 5] * 1e-6;
tols = [0.01 0.10];
gap_merge = 100e-9;                 % micro-contacts of one impact
rom_name = @(model, m) sprintf('ROM_%sGA_Phi%03d_Q5_K0.000643.mat', model, m);
ir_name  = @(tag, m, n) sprintf('ROM_RubinIRG%sGA_Phi%03d_CC%03d_Q5_K0.000643.mat', tag, m, n);
c_mt = [0.165 0.471 0.839];         % MT
c_ir = [0.70 0.20 0.50];            % RM-IR
c_sc = [0.10 0.20 0.50];            % RM-IR-SC
tint = @(c) 0.35 * c + 0.65;
fs = 8;

%% --- Data -------------------------------------------------------------
F = load(fullfile(d, rom_name('Rubin', m_star)), 't', 'y_contact', 'contact_force');
t = F.t(:)'; Yf = stack_normal(F.y_contact);
ev = contact_impacts(F.contact_force, gap_merge);
n_imp = arrayfun(@(tw) nnz([ev.t_start] < tw), T_w);
t_end = 1e6 * t(end);

S.MT = metrics(t, Yf, fullfile(d, rom_name('MT', m_star)), T_w, tols);
for v = {'IR', ''; 'SC', 'SC'}'
    S.(v{1}) = sweep(t, Yf, arrayfun(@(n) fullfile(d, ir_name(v{2}, m_star, n)), n_cc, 'Uni', 0), T_w, tols);
end
S.MTm = sweep(t, Yf, arrayfun(@(m) fullfile(d, rom_name('MT', m)), m_list, 'Uni', 0), T_w, tols);
S.SCm = sweep(t, Yf, arrayfun(@(m) fullfile(d, ir_name('SC', m, n_m)), m_list, 'Uni', 0), T_w, tols);
fprintf('T_w = %s us, RM impacts %s\n', mat2str(1e6 * T_w), mat2str(n_imp));
for v = {'MT', 'IR', 'SC', 'MTm', 'SCm'}
    q = S.(v{1});
    fprintf('  %-3s T1 %s | T10 %s | GREs %s | GREl %s\n', v{1}, mat2str(round(q.T1, 2)), ...
        mat2str(round(q.T10, 2)), mat2str(round(q.gre(1, :), 3)), mat2str(round(q.gre(2, :), 3)));
end
save(fullfile(out_dir, [out_name '_data.mat']), 'S', 'n_cc', 'm_list', 'n_m', 'T_w', 'n_imp', 't_end', 'm_star');

%% --- Figure -----------------------------------------------------------
xn = 1:numel(n_cc); xm = 1:numel(m_list);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 10]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

%% tracking time against m
ax_t = nexttile(tl, 3); hold(ax_t, 'on');
b10 = bar(ax_t, xm, [S.MTm.T10; S.SCm.T10]', 0.8, 'EdgeColor', 'none');
b10(1).FaceColor = tint(c_mt); b10(2).FaceColor = tint(c_sc);
bm = bar(ax_t, xm, [S.MTm.T1; S.SCm.T1]', 0.8, 'EdgeColor', 'none');
bm(1).FaceColor = c_mt; bm(2).FaceColor = c_sc;
track_axes(ax_t, t_end, fs, m_list);
head(ax_t, {'(b) F, $10^6$ g', sprintf('MT and RM-IR-SC, $n_L = %d$', n_m)}, fs);

%% tracking time against n_L
ax = nexttile(tl, 1, [1 2]); hold(ax, 'on');
b10 = bar(ax, xn, [S.IR.T10; S.SC.T10]', 0.8, 'EdgeColor', 'none');
b10(1).FaceColor = tint(c_ir); b10(2).FaceColor = tint(c_sc);
bh = bar(ax, xn, [S.IR.T1; S.SC.T1]', 0.8, 'EdgeColor', 'none');
bh(1).FaceColor = c_ir; bh(2).FaceColor = c_sc;
yline(ax, S.MT.T10, '--', 'Color', tint(c_mt), 'LineWidth', 1.1);
yline(ax, S.MT.T1,  '--', 'Color', c_mt, 'LineWidth', 1.1);
track_axes(ax, t_end, fs, n_cc);
ylabel(ax, 'tracking time [$\mu$s]', 'Interpreter', 'latex');
head(ax, {'(a) F, $10^6$ g', sprintf('RM, $m = %d$', m_star)}, fs);

%% GRE against m
ax = nexttile(tl, 6); hold(ax, 'on');
for w = 1:2
    ls = ternary(w == 1, '--', '-');
    for v = {'MTm', c_mt, '^'; 'SCm', c_sc, 'o'}'
        y = S.(v{1}).gre(w, :); ok = ~isnan(y);
        plot(ax, xm(ok), max(y(ok), 1e-3), ls, 'Color', v{2}, 'LineWidth', 1.1, ...
            'Marker', v{3}, 'MarkerSize', 4, 'MarkerFaceColor', ternary(w == 1, 'w', v{2}));
    end
end
gre_axes(ax, fs, m_list, '$m$');
head(ax, {sprintf('(d) $T_w = %g$ / $%g\\,\\mu$s', 1e6 * T_w), sprintf('%d / %d impacts', n_imp)}, fs);

%% GRE against n_L
ax = nexttile(tl, 4, [1 2]); hold(ax, 'on');
for w = 1:2
    ls = ternary(w == 1, '--', '-');
    yline(ax, max(S.MT.gre(w), 1e-3), ls, 'Color', c_mt, 'LineWidth', 0.9);
    for v = {'IR', c_ir; 'SC', c_sc}'
        y = S.(v{1}).gre(w, :); ok = ~isnan(y);
        plot(ax, xn(ok), max(y(ok), 1e-3), ls, 'Color', v{2}, 'LineWidth', 1.1, ...
            'Marker', 'o', 'MarkerSize', 4, 'MarkerFaceColor', ternary(w == 1, 'w', v{2}));
    end
end
gre_axes(ax, fs, n_cc, '$n_L$');
ylabel(ax, 'GRE on $T_w$ [\%]', 'Interpreter', 'latex');
head(ax, {sprintf('(c) $T_w = %g$ / $%g\\,\\mu$s', 1e6 * T_w), sprintf('%d / %d impacts', n_imp)}, fs);

%% legend
gc = [0.3 0.3 0.3];
h = [bm(1) bh(1) bh(2)];
h(4) = plot(ax_t, NaN, NaN, '--', 'Color', c_mt, 'LineWidth', 1.1);
h(5) = patch(ax_t, NaN, NaN, gc, 'EdgeColor', 'none');
h(6) = patch(ax_t, NaN, NaN, tint(gc), 'EdgeColor', 'none');
h(7) = plot(ax_t, NaN, NaN, '-', 'Color', 'k', 'LineWidth', 1.0);
h(8) = plot(ax_t, NaN, NaN, '--o', 'Color', gc, 'LineWidth', 1.1, 'MarkerFaceColor', 'w', 'MarkerSize', 4);
h(9) = plot(ax_t, NaN, NaN, '-o', 'Color', gc, 'LineWidth', 1.1, 'MarkerFaceColor', gc, 'MarkerSize', 4);
lg = legend(ax_t, h, {'MT', 'RM-IR', 'RM-IR-SC', sprintf('MT, $m = %d$', m_star), 'within 1\,\%', ...
    'within 10\,\%', 'end of the run', 'GRE, short $T_w$', 'GRE, long $T_w$'}, ...
    'Interpreter', 'latex', 'FontSize', fs - 1, 'Orientation', 'horizontal', 'Box', 'off', 'NumColumns', 5);
lg.Layout.Tile = 'north';
exportgraphics(fig, fullfile(out_dir, [out_name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, [out_name '.png']), 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', fullfile(out_dir, out_name));

%% =====================================================================
function q = sweep(t, Yf, files, T_w, tols)
% Metrics of a list of runs; NaN where the run is missing.
    n = numel(files);
    q = struct('T1', nan(1, n), 'T10', nan(1, n), 'gre', nan(2, n));
    for i = 1:n
        if ~isfile(files{i}), continue; end
        r = metrics(t, Yf, files{i}, T_w, tols);
        q.T1(i) = r.T1; q.T10(i) = r.T10; q.gre(:, i) = r.gre;
    end
end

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

function head(ax, txt, fs)
    title(ax, txt, 'Interpreter', 'latex', 'FontSize', fs - 1, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
end

function track_axes(ax, t_end, fs, x)
    yline(ax, t_end, '-', 'Color', 'k', 'LineWidth', 1.0);
    ylim(ax, [0 1.08 * t_end]);
    set(ax, 'YTick', 0:t_end);
    style(ax, fs, x);
end

function gre_axes(ax, fs, x, xl)
    set(ax, 'YScale', 'log', 'YTick', 10.^(-3:1:2), 'YMinorGrid', 'off', 'YMinorTick', 'off');
    ylim(ax, [1e-3 2e2]);             % top tick below the edge: titles stay aligned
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
