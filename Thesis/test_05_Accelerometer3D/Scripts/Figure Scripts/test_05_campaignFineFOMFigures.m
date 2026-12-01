%% =====================================================================
%  CAMPAIGN FIGURES AGAINST THE FOM - 3D accelerometer, fine mesh, case F,
%  h = 0.125 ns, 5 us
%
%  Same figures as test_05_campaignFineFigures, with the FOM as reference
%  instead of RM m = 500, and RM drawn as one more model. Written to
%  campFineFOM_*, the RM-referenced campFine_* are left as they are.
%
%  Read from results/THESIS/CampaignFine_F1 (test_05_campaignFine). F:
%  fine mesh Accel3D_V1_F (11240 contact DOFs), 10^6 g along +z, k_mult
%  6.43e-4. The FOM (FOMGA_Q5_K0.000643.mat, arrived 2026-11-23, same
%  configuration as the ROMs, run_config_FOM.mat) covers 0-10 us; it is cut
%  at 5 us, the end of the ROM runs. Its CPU time covers the 10 us: the cost
%  of 0-5 us is taken as half of it, since both halves have about the same
%  number of steps with contact (10851 and 10586). It is an estimate.
%  Short window 0-3 us, long window 0-5 us.
%
%    campFineFOM_ncc        GRE and impulse per node against n_cc at m = 500,
%                           RM-IR and RM-IR+SC; MT m = 500, RM m = 500 and
%                           the step resolution as horizontal lines
%    campFineFOM_m          GRE and impulse per node against m: MT, and
%                           RM-IR+SC n_cc = 87; RM m = 500 as a line
%    campFineFOM_cost       GRE and impulse per node over 0-5 us against the
%                           CPU time of the run; FOM as a vertical line
%    campFineFOM_track      instantaneous error against time, and the step
%                           resolution (0.125 against 0.0625 ns)
%    campFineFOM_transient  displacement along z (up positive, one scale for
%                           all panels) of the most penetrating node of each
%                           face, and e(t) on all contact nodes
%    campFineFOM_bars       one row: tracking time (bars), GRE and impulse
%                           per node against n_cc
%    campFineFOM_table.tex  DOFs, online time, tracking time 1 % (10 %),
%                           speedup against the FOM
%
%  The step resolution is RM-IR+SC n_cc = 702 at 0.125 against 0.0625 ns
%  (results/THESIS/CampaignFine_F1/h_check, runs of 2026-10-26): differences
%  below it cannot be attributed to the reduction. Those two runs predate the
%  SC displacement, which does not matter here: both lack it alike.
%
%  Metrics as in test_05_campaignFigures: GRE on the normal displacement of
%  every contact node, Frobenius norm over the window, relative to the FOM;
%  impulse per node: relative 2-norm of the difference of the per-node
%  impulses over the window; e(t) normalised by the largest FOM norm.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);
d       = fullfile(test_root, 'results', 'THESIS', 'CampaignFine_F1');
fig_dir = fullfile(test_root, 'figures');

tex   = 'F, $10^6$ g';
Tw    = [3 5] * 1e-6;          % short, long window
cc_sc = [22 44 87 175 351 702 1405];
cc_ir = [22 87 351 1405];
m_mt  = [500 1000 2000];
m_sc  = [200 500 1000];
k_tag = '0.000643';
rom_name = @(model, m) sprintf('ROM_%sGA_Phi%03d_Q5_K%s.mat', model, m, k_tag);
ir_name  = @(sc, m, n) sprintf('ROM_RubinIRG%sGA_Phi%03d_CC%03d_Q5_K%s.mat', ...
                               ternary(sc, 'SC', ''), m, n, k_tag);

sty.MT = struct('c', [0.165 0.471 0.839], 'm', '^', 'name', 'MT');
sty.IR = struct('c', [0.922 0.408 0.204], 'm', 's', 'name', 'RM-IR');
sty.SC = struct('c', [0.384 0.314 0.839], 'm', 'd', 'name', 'RM-IR+SC');
sty.RM = struct('c', [0.106 0.686 0.478], 'm', 'o', 'name', 'RM');
c_h  = [0.45 0.45 0.45];
fs = 8; panel = 'abcdefghi';
ylab = {'GRE [\%]', 'Impulse per node [\%]'};

%% --- 1. Metrics ----------------------------------------------------------
fom_file = fullfile(d, sprintf('FOMGA_Q5_K%s.mat', k_tag));
R = load_run(fom_file, Tw(2));             % reference, cut at 5 us
tol_t = [1 0.1 10] / 100;      % tracking tolerances on e(t)
% columns: GRE 0-3, GRE 0-5, impulse 0-3, impulse 0-5, cpu, t_track at tol_t
met = @(B) [gre_win(R, B, Tw(1)), gre_win(R, B, Tw(2)), ...
            impulse_err(R.cf, B.cf, Tw(1)), impulse_err(R.cf, B.cf, Tw(2)), B.cpu, ...
            arrayfun(@(tol) t_track(R, B, tol), tol_t)];
M.RM = met(load_run(fullfile(d, rom_name('Rubin', 500))));
M.MT = cell2mat(arrayfun(@(m) met(load_run(fullfile(d, rom_name('MT', m)))), m_mt(:), 'Uni', 0));
M.SC = cell2mat(arrayfun(@(n) met(load_run(fullfile(d, ir_name(true, 500, n)))), cc_sc(:), 'Uni', 0));
M.IR = cell2mat(arrayfun(@(n) met(load_run(fullfile(d, ir_name(false, 500, n)))), cc_ir(:), 'Uni', 0));
M.SCm = cell2mat(arrayfun(@(m) met(load_run(fullfile(d, ir_name(true, m, 87)))), m_sc(:), 'Uni', 0));
% step resolution: same model at 0.125 against 0.0625 ns
H1 = load_run(fullfile(d, 'h_check', 'h0125', ir_name(true, 500, 702)));
H2 = load_run(fullfile(d, 'h_check', 'h0625', ir_name(true, 500, 702)));
M.h = [gre_win(H2, H1, Tw(1)), gre_win(H2, H1, Tw(2)), ...
       impulse_err(H2.cf, H1.cf, Tw(1)), impulse_err(H2.cf, H1.cf, Tw(2)), NaN, ...
       arrayfun(@(tol) t_track(H2, H1, tol), tol_t)];

fprintf('\n%-26s %8s %8s %8s %8s %9s %8s %8s %8s\n', 'against FOM', 'GRE 0-3', 'GRE 0-5', ...
    'imp 0-3', 'imp 0-5', 'cpu [s]', 't 1%', 't 0.1%', 't 10%');
prow = @(s, v) fprintf('%-26s %8.3f %8.3f %8.2f %8.2f %9.0f %8.2f %8.2f %8.2f\n', s, v);
prow('RM m 500', M.RM);
for i = 1:numel(m_mt), prow(sprintf('MT m %d', m_mt(i)), M.MT(i, :)); end
for i = 1:numel(cc_sc), prow(sprintf('RM-IR+SC n_cc %d', cc_sc(i)), M.SC(i, :)); end
for i = 1:numel(cc_ir), prow(sprintf('RM-IR n_cc %d', cc_ir(i)), M.IR(i, :)); end
for i = 1:numel(m_sc), prow(sprintf('RM-IR+SC 87, m %d', m_sc(i)), M.SCm(i, :)); end
prow('step resolution', M.h);
fprintf('FOM: cpu %.0f s for 0-5 us (half of the 10 us run, estimate)\n', R.cpu);

%% --- 2. campFineFOM_ncc ---------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 6.5]);
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
hleg = gobjects(0);
for ic = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    col = 2 * ic;                                  % long window
    h = yline(ax, M.MT(1, col), '--', 'Color', sty.MT.c, 'LineWidth', 1.1, ...
        'DisplayName', 'MT $m = 500$, full interface');
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    h = yline(ax, M.RM(col), '-.', 'Color', sty.RM.c, 'LineWidth', 1.2, ...
        'DisplayName', 'RM $m = 500$, full interface');
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    h = yline(ax, M.h(col), ':', 'Color', c_h, 'LineWidth', 1.3, ...
        'DisplayName', 'step resolution');
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    for key = {'IR', 'SC'}
        st = sty.(key{1}); cc = ternary(strcmp(key{1}, 'SC'), cc_sc, cc_ir);
        h = plot(ax, cc, M.(key{1})(:, col), [st.m '-'], 'Color', st.c, 'MarkerFaceColor', st.c, ...
            'MarkerSize', 4.5, 'LineWidth', 1.2, 'DisplayName', [st.name ', 0--5 $\mu$s']);
        if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
        h = plot(ax, cc, M.(key{1})(:, col - 1), [st.m '--'], 'Color', st.c, 'MarkerFaceColor', 'w', ...
            'MarkerSize', 4.5, 'LineWidth', 1.0, 'DisplayName', [st.name ', 0--3 $\mu$s']);
        if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    end
    v = [M.MT(1, col), M.RM(col), M.h(col - 1:col), reshape(M.IR(:, col - 1:col), 1, []), reshape(M.SC(:, col - 1:col), 1, [])];
    set(ax, 'XScale', 'log', 'XTick', cc_sc, 'XLim', [17 1800], 'YScale', 'log');
    ylim(ax, [min(v) / 2, max(v) * 2]);
    set(ax, 'YTick', 10.^(-4:3));
    ylabel(ax, ylab{ic}, 'Interpreter', 'latex');
    xlabel(ax, '$n_L$ (of 11\,240 interface DOFs)', 'Interpreter', 'latex');
    title(ax, sprintf('(%s) %s, $m = 500$, %s against FOM', panel(ic), tex, ...
        ternary(ic == 1, 'GRE', 'impulse per node')), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    style_ax(ax, fs);
end
lg = legend(hleg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
    'Box', 'off', 'NumColumns', 4);
lg.Layout.Tile = 'north';
save_fig(fig, fullfile(fig_dir, 'campFineFOM_ncc'));

%% --- 3. campFineFOM_m -----------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 6.5]);
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
hleg = gobjects(0);
ser = {'MT', m_mt, M.MT, 'MT'; 'SC', m_sc, M.SCm, 'RM-IR+SC $n_L = 87$'};
for ic = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    col = 2 * ic;
    h = yline(ax, M.h(col), ':', 'Color', c_h, 'LineWidth', 1.3, 'DisplayName', 'step resolution');
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    h = yline(ax, M.RM(col), '-.', 'Color', sty.RM.c, 'LineWidth', 1.2, 'DisplayName', 'RM $m = 500$');
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    for k = 1:size(ser, 1)
        st = sty.(ser{k, 1});
        h = plot(ax, ser{k, 2}, ser{k, 3}(:, col), [st.m '-'], 'Color', st.c, 'MarkerFaceColor', st.c, ...
            'MarkerSize', 4.5, 'LineWidth', 1.2, 'DisplayName', [ser{k, 4} ', 0--5 $\mu$s']);
        if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
        h = plot(ax, ser{k, 2}, ser{k, 3}(:, col - 1), [st.m '--'], 'Color', st.c, 'MarkerFaceColor', 'w', ...
            'MarkerSize', 4.5, 'LineWidth', 1.0, 'DisplayName', [ser{k, 4} ', 0--3 $\mu$s']);
        if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    end
    set(ax, 'XScale', 'log', 'XTick', [200 500 1000 2000], 'XLim', [150 2700], 'YScale', 'log');
    pad_log(ax);
    ylabel(ax, ylab{ic}, 'Interpreter', 'latex');
    xlabel(ax, '$m$', 'Interpreter', 'latex');
    title(ax, sprintf('(%s) %s, %s against FOM', panel(ic), tex, ...
        ternary(ic == 1, 'GRE', 'impulse per node')), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    style_ax(ax, fs);
end
lg = legend(hleg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
    'Box', 'off', 'NumColumns', 3);
lg.Layout.Tile = 'north';
save_fig(fig, fullfile(fig_dir, 'campFineFOM_m'));

%% --- 4. campFineFOM_cost ----------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 7.5]);
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
hleg = gobjects(0);
for ic = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    col = 2 * ic;
    st = sty.MT;
    h = plot(ax, M.MT(:, 5), M.MT(:, col), [st.m '-'], 'Color', st.c, 'MarkerFaceColor', st.c, ...
        'MarkerSize', 4.5, 'LineWidth', 1.0, 'DisplayName', 'MT, $m$ 500--2000');
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    for key = {'IR', 'SC'}
        st = sty.(key{1}); cc = ternary(strcmp(key{1}, 'SC'), cc_sc, cc_ir);
        h = plot(ax, M.(key{1})(:, 5), M.(key{1})(:, col), [st.m '-'], 'Color', st.c, ...
            'MarkerFaceColor', st.c, 'MarkerSize', 4.5, 'LineWidth', 1.0, ...
            'DisplayName', sprintf('%s, $n_L$ %d--%d', st.name, cc(1), cc(end)));
        if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
        % n_cc next to the markers: RM-IR+SC on the right, RM-IR alternately
        % below and above, so that neighbouring labels do not overlap
        is_sc = strcmp(key{1}, 'SC');
        for j = 1:numel(cc)
            up = ~is_sc && mod(j, 2) == 0;
            text(ax, M.(key{1})(j, 5) * ternary(is_sc, 1.12, 1), ...
                M.(key{1})(j, col) * ternary(is_sc, 1, ternary(up, 1.25, 1 / 1.25)), ...
                sprintf('%d', cc(j)), 'FontSize', fs - 2, 'Color', st.c, 'Interpreter', 'latex', ...
                'HorizontalAlignment', ternary(is_sc, 'left', 'center'), ...
                'VerticalAlignment', ternary(is_sc, 'middle', ternary(up, 'bottom', 'top')));
        end
    end
    h = yline(ax, M.h(col), ':', 'Color', c_h, 'LineWidth', 1.3, 'DisplayName', 'step resolution');
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    st = sty.RM;
    h = plot(ax, M.RM(5), M.RM(col), st.m, 'Color', st.c, 'MarkerFaceColor', st.c, ...
        'MarkerSize', 6, 'LineWidth', 1.0, 'DisplayName', 'RM $m = 500$, full interface');
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    h = xline(ax, R.cpu, '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 1.4, ...
        'DisplayName', sprintf('FOM (reference, $\\approx$ %.0f h)', R.cpu / 3600));
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [1e2 1e6]);
    pad_log(ax);
    xlabel(ax, 'CPU time of the 5 $\mu$s run [s]', 'Interpreter', 'latex');
    ylabel(ax, [ylab{ic}(1:end-5) ' 0--5 $\mu$s [\%]'], 'Interpreter', 'latex');
    title(ax, sprintf('(%s) %s, $m = 500$', panel(ic), tex), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    style_ax(ax, fs);
    ax.XGrid = 'on';
end
lg = legend(hleg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
    'Box', 'off', 'NumColumns', 3);
lg.Layout.Tile = 'north';
save_fig(fig, fullfile(fig_dir, 'campFineFOM_cost'));

%% --- 5. campFineFOM_track ---------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 6.5]);
ax = axes(fig); hold(ax, 'on');
plot_err(ax, H2, H1, ':', [0.1 0.1 0.1], 'RM-IR+SC $n_L = 702$, 0.125 against 0.0625 ns', 1.4);
runs = {rom_name('Rubin', 500),   sty.RM.c,         'RM $m = 500$'
        rom_name('MT', 500),      sty.MT.c,         'MT $m = 500$'
        ir_name(false, 500, 87),  sty.IR.c,         'RM-IR $n_L = 87$'
        ir_name(true, 500, 22),   tint(sty.SC.c),   'RM-IR+SC $n_L = 22$'
        ir_name(true, 500, 87),   sty.SC.c,         'RM-IR+SC $n_L = 87$'
        ir_name(true, 500, 702),  0.6 * sty.SC.c,   'RM-IR+SC $n_L = 702$'};
for k = 1:size(runs, 1)
    plot_err(ax, R, load_run(fullfile(d, runs{k, 1})), '-', runs{k, 2}, runs{k, 3}, 1.1);
end
yline(ax, 1, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0, 'HandleVisibility', 'off');
set(ax, 'YScale', 'log', 'YTick', 10.^(-4:2), 'XLim', [0 5]);
ylim(ax, [1e-4 3e2]);
ylabel(ax, 'Error$(t)$ [\%]', 'Interpreter', 'latex');
xlabel(ax, 'Time [$\mu$s]', 'Interpreter', 'latex');
title(ax, sprintf('%s, $m = 500$, against FOM (step resolution dotted)', tex), ...
    'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
legend(ax, 'Interpreter', 'latex', 'FontSize', fs - 1, 'Location', 'eastoutside', 'Box', 'off');
style_ax(ax, fs);
ax.XGrid = 'on';
save_fig(fig, fullfile(fig_dir, 'campFineFOM_track'));

%% --- 6. campFineFOM_transient -----------------------------------------------
n_cc = 87;
C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
YF = load(fom_file, 't', 'y_contact');
kf = YF.t <= Tw(2) + 1e-12;
for f = fieldnames(YF.y_contact)'
    YF.y_contact.(f{1}).normal = YF.y_contact.(f{1}).normal(:, kf);
end
Y.FOM = YF.y_contact;
Y.RM = get_yc(fullfile(d, rom_name('Rubin', 500)));
Y.MT = get_yc(fullfile(d, rom_name('MT', 500)));
Y.IR = get_yc(fullfile(d, ir_name(false, 500, n_cc)));
Y.SC = get_yc(fullfile(d, ir_name(true, 500, n_cc)));
P.FOM = {'FOM (reference)',          [0.10 0.10 0.10],    '-',  1.8};
P.RM = {'RM, $m = 500$',             sty.RM.c,            '-',  1.2};
P.MT = {'MT, $m = 500$',             sty.MT.c,            '-',  1.2};
P.IR = {'RM-IR',                     [0.58 0.24 0.69],    '--', 1.6};
P.SC = {'RM-IR-SC',                  [0.70 0.05 0.10],    '--', 1.6};
keys = {'FOM', 'RM', 'MT', 'IR', 'SC'};
tu = 1e6 * YF.t(kf);
tu = tu(:)';
clear YF
stops = {'A', 'B', 'C', 'D'}; sides = {'top', 'bot'};

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 17]);
tl = tiledlayout(fig, numel(stops) + 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
axs = gobjects(0);
for i = 1:numel(stops)
    for j = 1:numel(sides)
        f = sprintf('stop_%s_%s', stops{i}, sides{j});
        g = C.Interfaces.(f).gap_nodes(:);
        [~, n] = max(max(Y.FOM.(f).normal - g, [], 2));
        ax = nexttile(tl); hold(ax, 'on'); axs(end+1) = ax; %#ok<SAGROW>
        sg = ternary(strcmp(sides{j}, 'bot'), -1, 1);   % normal points to the stopper: down on the lower face
        yline(ax, sg * g(n), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0, 'HandleVisibility', 'off');
        for k = keys
            p = P.(k{1});
            plot(ax, tu, sg * Y.(k{1}).(f).normal(n, :), p{3}, 'Color', p{2}, 'LineWidth', p{4}, ...
                'DisplayName', p{1}, 'HandleVisibility', ternary(numel(axs) == 1, 'on', 'off'));
        end
        if j == 1, ylabel(ax, '$u_z$ [$\mu$m]', 'Interpreter', 'latex'); end
        title(ax, sprintf('(%s) stop %s, %s', panel(numel(axs)), stops{i}, sides{j}), ...
            'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        v = [sg * Y.FOM.(f).normal(n, :), sg * g(n)];
        yl = [min(v) max(v)];
        ylim(ax, yl + 0.04 * diff(yl) * [-1 1]);
        if i == numel(stops), xlabel(ax, 'Time [$\mu$s]', 'Interpreter', 'latex'); end
    end
end
yl = cell2mat(arrayfun(@(a) ylim(a), axs(:), 'UniformOutput', false));
set(axs, 'YLim', [min(yl(:, 1)) max(yl(:, 2))]);      % all displacement panels on the same scale
ax = nexttile(tl, [1 2]); hold(ax, 'on'); axs(end+1) = ax;
for k = keys(2:end)
    plot_err(ax, R, struct('t', R.t, 'Y', stack_normal(Y.(k{1}))), '-', P.(k{1}){2}, '', 1.2);
end
yline(ax, 1, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
set(ax, 'YScale', 'log', 'YTick', 10.^(-4:2:2), 'YMinorGrid', 'off', 'YMinorTick', 'off');
ylim(ax, [1e-4 1e2]);
ylabel(ax, '$e(t)$ [\%]', 'Interpreter', 'latex');
xlabel(ax, 'Time [$\mu$s]', 'Interpreter', 'latex');
title(ax, sprintf('(%s) error on all contact nodes, against FOM', panel(numel(axs))), ...
    'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
for a = axs
    a.TitleHorizontalAlignment = 'left';
    set(a, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
    if ~isempty(a.Toolbar), a.Toolbar.Visible = 'off'; end
end
linkaxes(axs, 'x'); xlim(axs(end), [0 tu(end)]);
lg = legend(axs(1), 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
    'Box', 'off', 'NumColumns', 5);
lg.Layout.Tile = 'north';
title(tl, sprintf('%s, fine mesh, $m = 500$, $n_L = %d$', tex, n_cc), 'Interpreter', 'latex', 'FontSize', fs);
save_fig(fig, fullfile(fig_dir, 'campFineFOM_transient'));

%% --- 7. campFineFOM_bars ------------------------------------------------------
% One row: (a) tracking time as grouped bars against n_cc at m = 500, full
% colour within 0.1 %, light within 1 %; (b) GRE and (c) impulse per node
% against n_cc as in campFineFOM_ncc. MT and RM m = 500 as horizontal lines.
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 24 7]);
tl  = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
hleg = gobjects(0);

ax = nexttile(tl); hold(ax, 'on');
keys = {'IR', 'SC'};
Yt = @(col) [on_grid(cc_sc, cc_ir, M.IR(:, col)), M.SC(:, col)];
bl = bar(ax, Yt(6), 'grouped', 'BarWidth', 0.8, 'EdgeColor', 'none');
bs = bar(ax, Yt(7), 'grouped', 'BarWidth', 0.8, 'EdgeColor', 'none');
for s = 1:2
    bl(s).FaceColor = tint(sty.(keys{s}).c); bl(s).HandleVisibility = 'off';
    bs(s).FaceColor = sty.(keys{s}).c;       bs(s).HandleVisibility = 'off';
end
yline(ax, M.MT(1, 6), '--', 'Color', tint(sty.MT.c), 'LineWidth', 1.1, 'HandleVisibility', 'off');
yline(ax, M.MT(1, 7), '--', 'Color', sty.MT.c, 'LineWidth', 1.1, 'HandleVisibility', 'off');
yline(ax, M.RM(6), '-.', 'Color', tint(sty.RM.c), 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(ax, M.RM(7), '-.', 'Color', sty.RM.c, 'LineWidth', 1.2, 'HandleVisibility', 'off');
ylim(ax, [0 1e6 * Tw(2) * 1.08]);
set(ax, 'XTick', 1:numel(cc_sc), 'XTickLabel', string(cc_sc));
xlim(ax, [0.4 numel(cc_sc) + 0.6]);
ylabel(ax, 'Tracking time [$\mu$s]', 'Interpreter', 'latex');
xlabel(ax, '$n_L$', 'Interpreter', 'latex');
title(ax, '(a) tracking time: full $< 0.1\,\%$, light $< 1\,\%$', ...
    'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
style_ax(ax, fs);

for ic = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    col = 2 * ic;                                  % long window
    h = yline(ax, M.MT(1, col), '--', 'Color', sty.MT.c, 'LineWidth', 1.1, ...
        'DisplayName', 'MT $m = 500$, full interface');
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    h = yline(ax, M.RM(col), '-.', 'Color', sty.RM.c, 'LineWidth', 1.2, ...
        'DisplayName', 'RM $m = 500$, full interface');
    if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    for key = keys
        st = sty.(key{1}); cc = ternary(strcmp(key{1}, 'SC'), cc_sc, cc_ir);
        h = plot(ax, cc, M.(key{1})(:, col), [st.m '-'], 'Color', st.c, 'MarkerFaceColor', st.c, ...
            'MarkerSize', 4.5, 'LineWidth', 1.2, 'DisplayName', [st.name ', 0--5 $\mu$s']);
        if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
        h = plot(ax, cc, M.(key{1})(:, col - 1), [st.m '--'], 'Color', st.c, 'MarkerFaceColor', 'w', ...
            'MarkerSize', 4.5, 'LineWidth', 1.0, 'DisplayName', [st.name ', 0--3 $\mu$s']);
        if ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
    end
    v = [M.MT(1, col), M.RM(col), reshape(M.IR(:, col - 1:col), 1, []), reshape(M.SC(:, col - 1:col), 1, [])];
    set(ax, 'XScale', 'log', 'XTick', cc_sc, 'XLim', [17 1800], 'YScale', 'log');
    ylim(ax, [min(v) / 2, max(v) * 2]);
    set(ax, 'YTick', 10.^(-4:3));
    ylabel(ax, ylab{ic}, 'Interpreter', 'latex');
    xlabel(ax, '$n_L$', 'Interpreter', 'latex');
    title(ax, sprintf('(%s) %s', panel(ic + 1), ternary(ic == 1, 'GRE', 'impulse per node')), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    style_ax(ax, fs);
end
lg = legend(hleg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
    'Box', 'off', 'NumColumns', 6);
lg.Layout.Tile = 'north';
title(tl, sprintf('%s, fine mesh, $m = 500$, against FOM', tex), ...
    'Interpreter', 'latex', 'FontSize', fs);
save_fig(fig, fullfile(fig_dir, 'campFineFOM_bars'));

%% --- 8. campFineFOM_table ----------------------------------------------------
% ROM size, online CPU time, tracking time within 1 % (10 %) and online
% speedup against the FOM. Size: m for MT, m + n_c for RM, m + n_cc with IR.
C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
n_c = sum(structfun(@(s) numel(s.gap_nodes), C.Interfaces));
trk = @(v) ternary(isnan(v(6)), '--', sprintf('%s (%s)', t_str(v(6), Tw(2)), t_str(v(8), Tw(2))));
CF = load(fullfile(d, 'run_config_FOM.mat'), 'n_dofs_fom');
rows = {'FOM (reference, $\approx$ half of the 10\,$\mu$s run)', CF.n_dofs_fom, [NaN(1, 4), R.cpu, NaN(1, 3)]
        'RM, $m = 500$', 500 + n_c, M.RM};
for i = 1:numel(m_mt)
    rows(end+1, :) = {sprintf('MT, $m = %d$', m_mt(i)), m_mt(i), M.MT(i, :)}; %#ok<SAGROW>
end
for i = 1:numel(cc_ir)
    rows(end+1, :) = {sprintf('RM-IR, $n_L = %d$', cc_ir(i)), 500 + cc_ir(i), M.IR(i, :)}; %#ok<SAGROW>
end
for i = 1:numel(cc_sc)
    rows(end+1, :) = {sprintf('RM-IR+SC, $n_L = %d$', cc_sc(i)), 500 + cc_sc(i), M.SC(i, :)}; %#ok<SAGROW>
end
grp = [2, 2 + numel(m_mt), 2 + numel(m_mt) + numel(cc_ir)];   % \addlinespace after these rows

fid = fopen(fullfile(fig_dir, 'campFineFOM_table.tex'), 'w');
fprintf(fid, '\\begin{tabular}{lrrcr}\n\\toprule\n');
fprintf(fid, ['ROM & DOFs & Online time [s] & Tracking time 1\\,\\%% (10\\,\\%%) [$\\mu$s] & ' ...
    'Speedup \\\\\n\\midrule\n']);
fprintf('\n%-28s %7s %10s %16s %8s\n', 'ROM', 'DOFs', 'online [s]', 'track 1% (10%)', 'speedup');
for i = 1:size(rows, 1)
    v = rows{i, 3};
    fprintf(fid, '%s & %d & %.0f & %s & %.1f \\\\\n', rows{i, 1}, rows{i, 2}, v(5), trk(v), R.cpu / v(5));
    fprintf('%-28s %7d %10.0f %16s %8.1f\n', regexprep(rows{i, 1}, '[\$\\{}]', ''), rows{i, 2}, ...
        v(5), trk(v), R.cpu / v(5));
    if ismember(i, grp), fprintf(fid, '\\addlinespace\n'); end
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
fclose(fid);
fprintf('Saved %s\n', fullfile(fig_dir, 'campFineFOM_table.tex'));

%% =====================================================================
function r = load_run(p, T)
% With T, the run is cut at T and its CPU time scaled by T / t_end (the
% FOM: the halves of its 10 us have about the same contact activity).
    L = load(p, 't', 'y_contact', 'contact_force', 'cpu_time');
    r.t   = L.t(:)';
    r.Y   = stack_normal(L.y_contact);
    r.cpu = L.cpu_time;
    r.cf  = L.contact_force;
    if nargin > 1
        k = r.t <= T + 1e-12;
        r.cpu = r.cpu * T / r.t(end);
        r.t = r.t(k); r.Y = r.Y(:, k);
        kc = r.cf.t(:)' <= T + 1e-12;
        r.cf.t = r.cf.t(kc); r.cf.F = r.cf.F(:, kc);
    end
end

function yc = get_yc(file)
    L = load(file, 'y_contact');
    yc = L.y_contact;
end

function Y = stack_normal(yc)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).normal]; %#ok<AGROW>
    end
end

function g = gre_win(A, B, T)
    ka = A.t <= T + 1e-12; kb = B.t <= T + 1e-12;
    g = 100 * norm(A.Y(:, ka) - B.Y(:, kb), 'fro') / norm(A.Y(:, ka), 'fro');
end

function e = err_t(A, B)
    n = min(numel(A.t), numel(B.t));
    e = sqrt(sum((A.Y(:, 1:n) - B.Y(:, 1:n)).^2, 1)) / max(sqrt(sum(A.Y(:, 1:n).^2, 1)));
end

function t1 = t_track(A, B, tol)
% First time e(t) exceeds tol [us]; the end of the run if it never does.
    e = err_t(A, B);
    k = find(e > tol, 1);
    if isempty(k), t1 = 1e6 * A.t(numel(e)); else, t1 = 1e6 * A.t(k); end
end

function s = t_str(t, T)
% Tracking time for the table: "5.00" means the whole run, never left the band.
    s = sprintf('%.2f', t);
    if t >= 1e6 * T - 1e-9, s = sprintf('$\\geq$ %.0f', 1e6 * T); end
end

function e = impulse_err(cfA, cfB, T)
    IA = node_impulse(cfA, T); IB = node_impulse(cfB, T);
    e = 100 * norm(IB - IA) / norm(IA);
end

function I = node_impulse(cf, T)
    t = cf.t(:)'; dt = t(2) - t(1);
    I = dt * full(sum(cf.F(:, t <= T + 1e-12), 2));
end

function plot_err(ax, A, B, ls, c, name, lw)
    e = err_t(A, B);
    vis = ternary(isempty(name), 'off', 'on');
    plot(ax, 1e6 * A.t(1:numel(e)), max(100 * e, 1e-6), ls, 'Color', c, 'LineWidth', lw, ...
        'DisplayName', name, 'HandleVisibility', vis);
end

function y = on_grid(x_all, x, v)
% Values v at x spread on the grid x_all, NaN where there is no run.
    y = nan(numel(x_all), 1);
    y(ismember(x_all, x)) = v;
end

function c = tint(c)
    c = 0.45 * c + 0.55;
end

function pad_log(ax)
    drawnow;
    yl = ylim(ax);
    ylim(ax, [yl(1) / 1.5, yl(2) * 1.5]);
    set(ax, 'YTick', 10.^(-4:3));
end

function style_ax(ax, fs)
    ax.TitleHorizontalAlignment = 'left';
    set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'YGrid', 'on', 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
end

function save_fig(fig, out)
    if ~exist(fileparts(out), 'dir'), mkdir(fileparts(out)); end
    exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [out '.png'], 'Resolution', 300);
    fprintf('Saved %s.{pdf,png}\n', out);
    close(fig);
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
