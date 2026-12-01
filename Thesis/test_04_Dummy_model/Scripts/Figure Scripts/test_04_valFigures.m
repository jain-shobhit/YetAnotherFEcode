%% =====================================================================
%  VALIDATION FIGURES - Section "Two-Dimensional Structures" of the thesis
%
%  From the B15F campaign (beta = 1.5e-10, 300 us, force at every step):
%    val_2d_cms_gre          GRE on T_w against m, MT / CB / RM, full interface
%    val_2d_ir_sc            GRE on T_w against n_L/n_b, IR and IR+SC at m*,
%                            with the full-interface ROM and MT (m = 300)
%    val_2d_hist             time history, V2 45 deg, RM m* with n_L = 16
%    val_2d_forces           impulse error per impact against n_L/n_b
%    val_2d_forces_duration  duration error per impact (appendix)
%
%  T_w is the comparison window of each configuration: 75 us, except V2 at
%  0 deg, whose predictability horizon is 24 us (two runs differing by 1e-9
%  in the shock separate by 1 % there), so it gets 20 us. Impacts are paired
%  with the FOM ones inside the same window (contact_impacts).
%
%  Mesh names follow the thesis: V1 = DummyStructureAbaqus_V4, V2 = _V5.
%  GRE as in test_04_postProcessing: contact DOFs along each face's direction,
%  Frobenius norm over the window.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
% V2 at 0 deg: ROMs at h = 0.125 ns against the FOM at 0.25 ns (test_04_rerunV2_00_h0125).
% V2 at 45 deg: IR and IR-SC at m* = 50 for CB and RM (test_04_rerunV2_45_m50).
cfgs = struct( ...
    'folder', {'Campaign2D_B15F_V4_dir000', 'Campaign2D_B15F_V4_dir045', ...
               'Campaign2D_B15F_V5_dir000_h0125', 'Campaign2D_B15F_V5_dir045_m50'}, ...
    'name',   {'V1, $0^\circ$', 'V1, $45^\circ$', 'V2, $0^\circ$', 'V2, $45^\circ$'}, ...
    'n_b',    {26, 26, 212, 212}, ...
    'T_w',    {75e-6, 75e-6, 20e-6, 75e-6});
m_list   = [50, 100, 200, 300];
m_mt_ref = 300;                     % MT reference line in the IR figures
t_match  = 2e-6;                    % pairing tolerance on the impact start
gap_merge = 100e-9;                 % micro-contacts of one impact
hist_cfg = 4; hist_method = 'Rubin'; hist_ncc = 16; hist_faces = {'R', 'B'}; hist_tend = 150e-6;
out_dir  = fullfile(test_root, 'figures');
fs = 8;

col.MT    = [0.165 0.471 0.839];  mk.MT = '^';  ms.MT = 4.5;
col.CB    = [0.922 0.408 0.204];  mk.CB = 's';  ms.CB = 6.5;
col.Rubin = [0.106 0.686 0.478];  mk.Rubin = 'o'; ms.Rubin = 4.5;
lbl.MT = 'MT'; lbl.CB = 'CB'; lbl.Rubin = 'RM';
panel = 'abcd';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% --- Data: GRE on T_w and impact errors for every file ----------------
D = struct();
for k = 1:numel(cfgs)
    d = fullfile(test_root, 'results', 'THESIS', cfgs(k).folder);
    C = load(fullfile(d, 'run_config.mat'), 'Interfaces', 'active_labels');
    F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'), 't', 'y_contact', 'contact_force');
    win = F.t(:)' <= cfgs(k).T_w + 1e-12;
    Yf  = stack_dir(F.y_contact, C, win);
    evF = contact_impacts(F.contact_force, gap_merge);
    evF = evF([evF.t_start] < cfgs(k).T_w);

    files = dir(fullfile(d, 'ROM_*.mat'));
    rows = struct('method', {}, 'phi', {}, 'n_cc', {}, 'gre', {}, 'dI', {}, 'dD', {}, 'missed', {});
    for j = 1:numel(files)
        tk = regexp(files(j).name, '^ROM_([A-Za-z]+?)GA_Phi(\d+)_', 'tokens', 'once');
        if isempty(tk), continue; end
        tc = regexp(files(j).name, '_CC(\d+)_', 'tokens', 'once');
        n_cc = 0; if ~isempty(tc), n_cc = str2double(tc{1}); end
        R = load(fullfile(d, files(j).name), 'y_contact', 'contact_force');
        g = 100 * norm(Yf - stack_dir(R.y_contact, C, win), 'fro') / norm(Yf, 'fro');
        [dI, dD, missed] = impact_errors(evF, contact_impacts(R.contact_force, gap_merge), t_match);
        rows(end+1) = struct('method', tk{1}, 'phi', str2double(tk{2}), 'n_cc', n_cc, ...
            'gre', g, 'dI', dI, 'dD', dD, 'missed', missed); %#ok<SAGROW>
    end
    D(k).rows = rows;
    D(k).n_fom_impacts = numel(evF);
    fprintf('%s: %d ROM files, %d FOM impacts in %g us\n', cfgs(k).folder, numel(rows), ...
        numel(evF), 1e6 * cfgs(k).T_w);
end
save(fullfile(out_dir, 'val_2d_data.mat'), 'D', 'cfgs');

%% --- Figure 1: CMS convergence in m ------------------------------------
fig = new_fig(16, 11.5);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:numel(cfgs)
    ax = nexttile(tl); hold(ax, 'on');
    for m = {'MT', 'CB', 'Rubin'}
        r = pick(D(k).rows, m{1}, [], 0);
        [~, o] = sort([r.phi]); r = r(o);
        plot(ax, [r.phi], [r.gre], '-', 'Color', col.(m{1}), 'LineWidth', 1.2, 'Marker', mk.(m{1}), ...
            'MarkerSize', ms.(m{1}), 'MarkerFaceColor', col.(m{1}), 'DisplayName', lbl.(m{1}));
    end
    set(ax, 'YScale', 'log', 'XTick', m_list); xlim(ax, [30 320]); ylim(ax, [1e-3 1e2]);
    set(ax, 'YTick', 10.^(-3:1:2));
    finish_panel(ax, k, panel, cfgs(k), fs, '$m$', gre_label());
    if k == 1, north_legend(ax, fs, 3); end
end
export(fig, fullfile(out_dir, 'val_2d_cms_gre'));

%% --- Figure 2: IR and IR+SC against n_L/n_b ----------------------------
fig = new_fig(16, 11.5);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:numel(cfgs)
    ax = nexttile(tl); hold(ax, 'on');
    mt = pick(D(k).rows, 'MT', m_mt_ref, 0);
    yline(ax, mt.gre, '-.', 'Color', col.MT, 'LineWidth', 1.1, 'HandleVisibility', 'off');
    for m = {'CB', 'Rubin'}
        plot_ir(ax, D(k).rows, m{1}, 'gre', cfgs(k).n_b, col, mk, ms, lbl);
    end
    xl = set_ncc_axis(ax, D(k).rows, cfgs(k).n_b);
    set(ax, 'YScale', 'log'); ylim(ax, [1e-3 1e2]); set(ax, 'YTick', 10.^(-3:1:2));
    finish_panel(ax, k, panel, cfgs(k), fs, '$n_L / n_b$', gre_label());
    xlim(ax, xl);
    if k == 1, ir_legend(ax, fs, col, m_mt_ref); end
end
export(fig, fullfile(out_dir, 'val_2d_ir_sc'));

%% --- Figure 4: impulse and duration errors per impact ------------------
for q = {'dI', 'val_2d_forces', 'impulse error per impact [\%]'; ...
         'dD', 'val_2d_forces_duration', 'duration error per impact [\%]'}'
    fig = new_fig(16, 11.5);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:numel(cfgs)
        ax = nexttile(tl); hold(ax, 'on');
        mt = pick(D(k).rows, 'MT', m_mt_ref, 0);
        yline(ax, max(mt.(q{1}), 1e-3), '-.', 'Color', col.MT, 'LineWidth', 1.1, 'HandleVisibility', 'off');
        for m = {'CB', 'Rubin'}
            plot_ir(ax, D(k).rows, m{1}, q{1}, cfgs(k).n_b, col, mk, ms, lbl);
        end
        xl = set_ncc_axis(ax, D(k).rows, cfgs(k).n_b);
        set(ax, 'YScale', 'log'); ylim(ax, [1e-3 1e3]); set(ax, 'YTick', 10.^(-3:1:3));
        t = cfgs(k); t.name = sprintf('%s, %d impacts', t.name, D(k).n_fom_impacts);
        finish_panel(ax, k, panel, t, fs, '$n_L / n_b$', q{3});
        xlim(ax, xl);
        if k == 1, ir_legend(ax, fs, col, m_mt_ref); end
    end
    export(fig, fullfile(out_dir, q{2}));
end

%% --- Figure 3: time history ---------------------------------------------
k = hist_cfg;
d = fullfile(test_root, 'results', 'THESIS', cfgs(k).folder);
C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'), 't', 'y_contact');
r = pick(D(k).rows, [hist_method 'IRGSC'], [], hist_ncc);
phi = r.phi;
H.full = load(fullfile(d, sprintf('ROM_%sGA_Phi%03d_Q1000_K10.mat', hist_method, phi)), 'y_contact');
H.IR   = load(fullfile(d, sprintf('ROM_%sIRGGA_Phi%03d_CC%03d_Q1000_K10.mat', hist_method, phi, hist_ncc)), 'y_contact');
H.SC   = load(fullfile(d, sprintf('ROM_%sIRGSCGA_Phi%03d_CC%03d_Q1000_K10.mat', hist_method, phi, hist_ncc)), 'y_contact');
hc.full = [0.55 0.55 0.55]; hc.IR = col.CB; hc.SC = col.MT;
hl.full = sprintf('%s, full interface ($m = %d$)', lbl.(hist_method), phi);
hl.IR   = sprintf('%s-IR, $n_L = %d$', lbl.(hist_method), hist_ncc);
hl.SC   = sprintf('%s-IR-SC, $n_L = %d$', lbl.(hist_method), hist_ncc);
keep = F.t(:)' <= hist_tend + 1e-12; tu = 1e6 * F.t(keep);
fig = new_fig(16, 11);
tl = tiledlayout(fig, numel(hist_faces) + 1, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
axs = gobjects(numel(hist_faces) + 1, 1);
for i = 1:numel(hist_faces)
    f = hist_faces{i}; g = C.Interfaces.(f).gap_nodes(:);
    [~, n] = max(max(F.y_contact.(f).normal(:, keep) - g, [], 2));
    axs(i) = nexttile(tl); hold(axs(i), 'on');
    yline(axs(i), 1e6 * g(n), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0, 'DisplayName', 'wall');
    plot(axs(i), tu, 1e6 * F.y_contact.(f).normal(n, keep), '-', 'Color', [0.1 0.1 0.1], ...
        'LineWidth', 1.6, 'DisplayName', 'FOM');
    for m = {'full', 'IR', 'SC'}
        plot(axs(i), tu, 1e6 * H.(m{1}).y_contact.(f).normal(n, keep), '--', 'Color', hc.(m{1}), ...
            'LineWidth', 1.1, 'DisplayName', hl.(m{1}));
    end
    ylabel(axs(i), sprintf('$u_n^{\\mathrm{%s}}$ [$\\mu$m]', f), 'Interpreter', 'latex');
    title(axs(i), sprintf('(%s) interface %s, $g_0 = %.1f\\,\\mu$m', panel(i), f, 1e6 * g(n)), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    axs(i).TitleHorizontalAlignment = 'left';
    set(axs(i), 'XTickLabel', []);
end
axs(end) = nexttile(tl); hold(axs(end), 'on');
Yf = stack_all(F.y_contact, keep); nf = max(sqrt(sum(Yf.^2, 1)));
for m = {'full', 'IR', 'SC'}
    g = 100 * sqrt(sum((Yf - stack_all(H.(m{1}).y_contact, keep)).^2, 1)) / nf;
    plot(axs(end), tu, max(g, 1e-6), '-', 'Color', hc.(m{1}), 'LineWidth', 1.1, 'HandleVisibility', 'off');
end
set(axs(end), 'YScale', 'log', 'YTick', 10.^(-4:2:2)); ylim(axs(end), [1e-4 1e2]);
ylabel(axs(end), 'GRE$(t)$ [\%]', 'Interpreter', 'latex');
xlabel(axs(end), 'Time [$\mu$s]', 'Interpreter', 'latex');
title(axs(end), sprintf('(%s) error on all contact nodes', panel(numel(hist_faces) + 1)), ...
    'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
axs(end).TitleHorizontalAlignment = 'left';
for a = axs', style(a, fs); end
linkaxes(axs, 'x'); xlim(axs(end), [0 tu(end)]);
lg = legend(axs(1), 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off');
lg.Layout.Tile = 'north';
export(fig, fullfile(out_dir, 'val_2d_hist'));
fprintf('Time history: %s, %s m = %d, n_L = %d\n', cfgs(k).folder, hist_method, phi, hist_ncc);

%% =====================================================================
function r = pick(rows, method, phi, n_cc)
    s = strcmp({rows.method}, method) & [rows.n_cc] == n_cc;
    if ~isempty(phi), s = s & [rows.phi] == phi; end
    r = rows(s);
end

function plot_ir(ax, rows, m, q, n_b, col, mk, ms, lbl)
    sc = pick_any(rows, [m 'IRGSC']);
    if isempty(sc), return; end
    phi = sc(1).phi;
    base = pick(rows, m, phi, 0);
    yline(ax, max(base.(q), 1e-3), ':', 'Color', col.(m), 'LineWidth', 1.0, 'HandleVisibility', 'off');
    for v = {'IRG', '-', col.(m), sprintf('%s-IR', lbl.(m)); 'IRGSC', '--', 'w', sprintf('%s-IR-SC', lbl.(m))}'
        r = pick_any(rows, [m v{1}]); r = r([r.phi] == phi);
        [~, o] = sort([r.n_cc]); r = r(o);
        y = max([r.(q)], 1e-3);
        plot(ax, [r.n_cc] / n_b, y, v{2}, 'Color', col.(m), 'LineWidth', 1.2, 'Marker', mk.(m), ...
            'MarkerSize', ms.(m), 'MarkerFaceColor', v{3}, 'DisplayName', v{4});
    end
end

function r = pick_any(rows, method)
    r = rows(strcmp({rows.method}, method));
end

function xl = set_ncc_axis(ax, rows, n_b)
    cc = unique([rows([rows.n_cc] > 0).n_cc]);
    x = cc / n_b;
    set(ax, 'XScale', 'log', 'XTick', x, 'XMinorTick', 'off', 'XMinorGrid', 'off', ...
        'XTickLabel', arrayfun(@(v) sprintf('%.2f', v), x, 'UniformOutput', false));
    xl = [x(1) / 1.3, x(end) * 1.3];
end

function [dI, dD, missed] = impact_errors(evF, evR, t_match)
% Mean relative error on impulse and duration over the FOM impacts paired with
% a ROM impact on the same face within t_match. A missed impact counts as a
% 100 % error on both: the ROM delivered nothing where the FOM did.
    eI = []; eD = []; used = false(size(evR)); missed = 0;
    for e = 1:numel(evF)
        c = find(strcmp({evR.face}, evF(e).face) & ~used);
        if ~isempty(c)
            [dt, m] = min(abs([evR(c).t_start] - evF(e).t_start));
        end
        if isempty(c) || dt > t_match
            missed = missed + 1; eI(end+1) = 1; eD(end+1) = 1; continue %#ok<AGROW>
        end
        m = c(m); used(m) = true;
        eI(end+1) = abs(evR(m).impulse - evF(e).impulse) / evF(e).impulse; %#ok<AGROW>
        eD(end+1) = abs(evR(m).duration - evF(e).duration) / evF(e).duration; %#ok<AGROW>
    end
    dI = 100 * mean(eI); dD = 100 * mean(eD);
end

function Y = stack_dir(yc, C, keep)
    ax = {'X', 'Y'}; Y = [];
    for f = C.active_labels(:)'
        Y = [Y; yc.(f{1}).(ax{C.Interfaces.(f{1}).dir})(:, keep)]; %#ok<AGROW>
    end
end

function Y = stack_all(yc, keep)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).X(:, keep); yc.(f{1}).Y(:, keep)]; %#ok<AGROW>
    end
end

function s = gre_label()
    s = 'GRE on $T_w$ [\%]';
end

function fig = new_fig(w, h)
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 w h]);
end

function finish_panel(ax, k, panel, c, fs, xlab, ylab)
    title(ax, sprintf('(%s) %s, $T_w = %g\\,\\mu$s', panel(k), c.name, 1e6 * c.T_w), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    if k > 2, xlabel(ax, xlab, 'Interpreter', 'latex'); end
    if mod(k, 2) == 1, ylabel(ax, ylab, 'Interpreter', 'latex'); end
    style(ax, fs);
end

function style(ax, fs)
    set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
end

function north_legend(ax, fs, nc)
    lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
        'Box', 'off', 'NumColumns', nc);
    lg.Layout.Tile = 'north';
end

function ir_legend(ax, fs, col, m_mt)
    plot(ax, NaN, NaN, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0, 'DisplayName', 'full interface ($m^*$)');
    plot(ax, NaN, NaN, '-.', 'Color', col.MT, 'LineWidth', 1.1, 'DisplayName', sprintf('MT, $m = %d$', m_mt));
    north_legend(ax, fs, 3);
end

function export(fig, base)
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [base '.png'], 'Resolution', 300);
    fprintf('  %s.{pdf,png}\n', base);
end
