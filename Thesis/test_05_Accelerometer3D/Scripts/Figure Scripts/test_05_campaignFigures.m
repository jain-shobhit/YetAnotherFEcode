%% =====================================================================
%  CAMPAIGN FIGURES - 3D accelerometer, coarse mesh, h = 0.25 ns, 15 us
%
%  Read from results/THESIS/Campaign3D_Sim<s>_h025 (test_05_campaign3D and
%  the 0.125 ns checks). Each sim is compared over its predictable window:
%  Sim1 (10^6 g along -z) over 0-4 us, beyond ~5-7 us every perturbation,
%  step or reduction, grows to O(1); Sim2 (3*10^5 g along +z) over 0-15 us.
%
%    camp3D_m       full interface against m: GRE and impulse per contact
%                   node over the window, 1 % tracking time t_1 (MT, RM)
%    camp3D_ncc     interface reduction at m* (Sim1 1000, Sim2 200): GRE and
%                   impulse per node against n_cc, RM-IR and RM-IR+SC; RM and
%                   MT at the same m as horizontal lines
%    camp3D_track   instantaneous error against time: (a) Sim1, ROMs at 0.25
%                   (solid) and 0.125 ns (dashed) against the FOM at the same
%                   step, and the two FOMs against each other; (b) Sim2 at
%                   m*, with RM at 0.125 against 0.25 ns as step resolution
%    camp3D_cost    GRE over the window against the CPU time of the 15 us
%                   run, every run of the campaign; the FOM as a vertical line
%
%  GRE: normal displacement of every contact node, Frobenius norm over the
%  window (test_05_campaignSweep). Impulse per node: relative 2-norm of the
%  difference of the per-node impulses over the window. Instantaneous error
%  and t_1: ||u_ROM(t) - u_FOM(t)|| / max_t ||u_FOM(t)||.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);
camp_dir = fullfile(test_root, 'results', 'THESIS');
fig_dir  = fullfile(test_root, 'figures');

sims   = struct('name', {'Sim1', 'Sim2'}, 'tex', {'D, $10^6$ g', 'U, $3\cdot10^5$ g'}, ...
                'T', {4e-6, 15e-6}, 'm', {[100 200 400 1000 2000], [100 200 400 1000]}, ...
                'm_star', {1000, 200});
cc_all = [16 32 64 128];
tol_t  = 0.01;
fom_name = 'FOMGA_Q5_K0.003125.mat';
rom_name = @(model, m) sprintf('ROM_%sGA_Phi%03d_Q5_K0.003125.mat', model, m);
ir_name  = @(sc, m, n) sprintf('ROM_RubinIRG%sGA_Phi%03d_CC%03d_Q5_K0.003125.mat', ...
                               ternary(sc, 'SC', ''), m, n);

sty.MT   = struct('c', [0.165 0.471 0.839], 'm', '^', 'name', 'MT');
sty.IR   = struct('c', [0.922 0.408 0.204], 'm', 's', 'name', 'RM-IR');
sty.SC   = struct('c', [0.384 0.314 0.839], 'm', 'd', 'name', 'RM-IR+SC');
sty.RM   = struct('c', [0.106 0.686 0.478], 'm', 'o', 'name', 'RM');
c_fom = [0.1 0.1 0.1];
tint  = @(c) 0.45 * c + 0.55;
fs = 8; panel = 'abcdef';

%% --- 1. Metrics ----------------------------------------------------------
for s = 1:2
    d = fullfile(camp_dir, ['Campaign3D_' sims(s).name '_h025']);
    F = load_run(fullfile(d, fom_name));
    Tw = sims(s).T;
    M = struct();
    for model = {'MT', 'Rubin'}
        key = ternary(strcmp(model{1}, 'Rubin'), 'RM', 'MT');
        for m = sims(s).m
            B = load_run(fullfile(d, rom_name(model{1}, m)));
            M.(key)(m == sims(s).m, :) = [gre_win(F, B, Tw), impulse_err(F.cf, B.cf, Tw), ...
                                          t_track(F, B, tol_t), B.cpu];
        end
    end
    for sc = [false true]
        key = ternary(sc, 'SC', 'IR');
        M.(key) = nan(numel(sims(s).m), numel(cc_all), 3);
        for m = sims(s).m
            for n = cc_all
                f = fullfile(d, ir_name(sc, m, n));
                if ~isfile(f), continue; end
                B = load_run(f);
                M.(key)(m == sims(s).m, n == cc_all, :) = ...
                    reshape([gre_win(F, B, Tw), impulse_err(F.cf, B.cf, Tw), B.cpu], 1, 1, 3);
            end
        end
    end
    M.fom_cpu = F.cpu;
    sims(s).M = M;
    sims(s).F = F;
end

%% --- 2. camp3D_m ---------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 10]);
tl  = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ylab = {'GRE [\%]', 'Impulse per node [\%]', '$t_1$ [$\mu$s]'};
hleg = gobjects(0);
for s = 1:2
    m = sims(s).m; M = sims(s).M; Tw = 1e6 * sims(s).T;
    for ic = 1:3
        ax = nexttile(tl); hold(ax, 'on');
        for key = {'MT', 'RM'}
            st = sty.(key{1});
            h = plot(ax, m, M.(key{1})(:, ic), [st.m '-'], 'Color', st.c, 'MarkerFaceColor', st.c, ...
                'MarkerSize', 4.5, 'LineWidth', 1.2, 'DisplayName', st.name);
            if s == 1 && ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
        end
        if ic < 3
            set(ax, 'YScale', 'log');
            pad_log(ax);
            ttl = sprintf('%s 0--%g $\\mu$s', ternary(ic == 1, 'GRE', 'impulse'), Tw);
        else
            T_end = 1e6 * sims(s).F.t(end);
            plot(ax, [m(1) / 1.3, m(end) * 1.3], T_end * [1 1], '-', 'Color', 'k', 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            ylim(ax, [0 1.1 * T_end]);
            ttl = 'tracking time';
        end
        set(ax, 'XScale', 'log', 'XTick', m, 'XLim', [m(1) / 1.3, m(end) * 1.3]);
        ylabel(ax, ylab{ic}, 'Interpreter', 'latex');
        if s == 2, xlabel(ax, '$m$', 'Interpreter', 'latex'); end
        title(ax, sprintf('(%s) %s, %s', panel(3 * (s - 1) + ic), sims(s).tex, ttl), ...
            'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        style_ax(ax, fs);
    end
end
hleg(end+1) = plot(nexttile(tl, 1), NaN, NaN, '-', 'Color', 'k', 'LineWidth', 1.0, ...
    'DisplayName', 'end of the run');
lg = legend(hleg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off');
lg.Layout.Tile = 'north';
save_fig(fig, fullfile(fig_dir, 'camp3D_m'));

%% --- 3. camp3D_ncc -------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 10]);
tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
hleg = gobjects(0);
for s = 1:2
    M = sims(s).M; Tw = 1e6 * sims(s).T;
    im = find(sims(s).m == sims(s).m_star);
    for ic = 1:2
        ax = nexttile(tl); hold(ax, 'on');
        for key = {'MT', 'RM'}
            st = sty.(key{1});
            h = yline(ax, M.(key{1})(im, ic), '--', 'Color', st.c, 'LineWidth', 1.1, ...
                'DisplayName', [st.name ', full interface']);
            if s == 1 && ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
        end
        for key = {'IR', 'SC'}
            st = sty.(key{1});
            h = plot(ax, cc_all, M.(key{1})(im, :, ic), [st.m '-'], 'Color', st.c, ...
                'MarkerFaceColor', st.c, 'MarkerSize', 4.5, 'LineWidth', 1.2, 'DisplayName', st.name);
            if s == 1 && ic == 1, hleg(end+1) = h; end %#ok<SAGROW>
        end
        set(ax, 'XScale', 'log', 'XTick', cc_all, 'XLim', [12 170], 'YScale', 'log');
        % the reference lines do not enter the automatic limits
        v = [M.MT(im, ic), M.RM(im, ic), M.IR(im, :, ic), M.SC(im, :, ic)];
        ylim(ax, [min(v) / 1.5, max(v) * 1.5]);
        set(ax, 'YTick', 10.^(-4:3));
        ylabel(ax, ylab{ic}, 'Interpreter', 'latex');
        if s == 2, xlabel(ax, '$n_L$', 'Interpreter', 'latex'); end
        title(ax, sprintf('(%s) %s, $m = %d$, %s 0--%g $\\mu$s', panel(2 * (s - 1) + ic), sims(s).tex, ...
            sims(s).m_star, ternary(ic == 1, 'GRE', 'impulse'), Tw), ...
            'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        style_ax(ax, fs);
    end
end
lg = legend(hleg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off');
lg.Layout.Tile = 'north';
save_fig(fig, fullfile(fig_dir, 'camp3D_ncc'));

%% --- 4. camp3D_track -----------------------------------------------------
d1 = fullfile(camp_dir, 'Campaign3D_Sim1_h025');
d2 = fullfile(camp_dir, 'Campaign3D_Sim2_h025');
F1 = sims(1).F; F1f = load_run(fullfile(d1, 'h0125_fom', fom_name));
F2 = sims(2).F;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 11]);
tl  = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(tl); hold(ax, 'on');
plot_err(ax, F1, F1f, '-', c_fom, 'FOM, 0.125 against 0.25 ns');
runs1 = {rom_name('Rubin', 1000), sty.RM.c, 'RM $m = 1000$'
         rom_name('Rubin', 2000), 0.55 * sty.RM.c, 'RM $m = 2000$'
         ir_name(true, 1000, 64), sty.SC.c, 'RM-IR+SC $m = 1000$, $n_L = 64$'};
for k = 1:size(runs1, 1)
    plot_err(ax, F1, load_run(fullfile(d1, runs1{k, 1})), '-', runs1{k, 2}, runs1{k, 3});
    plot_err(ax, F1f, load_run(fullfile(d1, 'h0125_rom15', runs1{k, 1})), '--', runs1{k, 2}, ...
        [runs1{k, 3} ', 0.125 ns']);
end
finish_track(ax, sprintf('(a) %s: solid 0.25 ns, dashed 0.125 ns, each against the FOM at its step', ...
    sims(1).tex), fs, false);

ax = nexttile(tl); hold(ax, 'on');
m2 = sims(2).m_star;
plot_err(ax, load_run(fullfile(d2, rom_name('Rubin', m2))), ...
    load_run(fullfile(d2, 'h0125_check', rom_name('Rubin', m2))), '-', tint(c_fom), ...
    sprintf('RM $m = %d$, 0.125 against 0.25 ns', m2));
runs2 = {rom_name('MT', m2), sty.MT.c, 'MT'
         ir_name(false, m2, 128), sty.IR.c, 'RM-IR $n_L = 128$'
         ir_name(true, m2, 128), sty.SC.c, 'RM-IR+SC $n_L = 128$'
         rom_name('Rubin', m2), sty.RM.c, 'RM'};
for k = 1:size(runs2, 1)
    plot_err(ax, F2, load_run(fullfile(d2, runs2{k, 1})), '-', runs2{k, 2}, runs2{k, 3});
end
finish_track(ax, sprintf('(b) %s, $m = %d$, against the FOM', sims(2).tex, m2), fs, true);
save_fig(fig, fullfile(fig_dir, 'camp3D_track'));

%% --- 5. camp3D_cost ------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 7.5]);
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
hleg = gobjects(0);
for s = 1:2
    M = sims(s).M;
    ax = nexttile(tl); hold(ax, 'on');
    for key = {'MT', 'RM'}
        st = sty.(key{1});
        h = plot(ax, M.(key{1})(:, 4), M.(key{1})(:, 1), [st.m '-'], 'Color', st.c, ...
            'MarkerFaceColor', st.c, 'MarkerSize', 4.5, 'LineWidth', 1.0, 'DisplayName', st.name);
        if s == 1, hleg(end+1) = h; end %#ok<SAGROW>
    end
    for key = {'IR', 'SC'}
        st = sty.(key{1});
        g = M.(key{1})(:, :, 1); c = M.(key{1})(:, :, 3);
        h = plot(ax, c(:), g(:), st.m, 'Color', st.c, 'MarkerSize', 4.5, 'LineWidth', 0.9, ...
            'DisplayName', [st.name ', $n_L$ 16--128']);
        if s == 1, hleg(end+1) = h; end %#ok<SAGROW>
    end
    h = xline(ax, M.fom_cpu, '-', 'Color', c_fom, 'LineWidth', 1.1, 'DisplayName', 'FOM');
    if s == 1, hleg(end+1) = h; end %#ok<SAGROW>
    set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', [5 1e5]);
    pad_log(ax);
    xlabel(ax, 'CPU time of the 15 $\mu$s run [s]', 'Interpreter', 'latex');
    if s == 1, ylabel(ax, 'GRE [\%]', 'Interpreter', 'latex'); end
    title(ax, sprintf('(%s) %s, GRE 0--%g $\\mu$s', panel(s), sims(s).tex, 1e6 * sims(s).T), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    style_ax(ax, fs);
    ax.XGrid = 'on';
end
lg = legend(hleg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off');
lg.Layout.Tile = 'north';
save_fig(fig, fullfile(fig_dir, 'camp3D_cost'));

%% =====================================================================
function r = load_run(p)
    L = load(p, 't', 'y_contact', 'contact_force', 'cpu_time');
    r.t   = L.t(:)';
    r.Y   = stack_normal(L.y_contact);
    r.cpu = L.cpu_time;
    r.cf  = [];
    if isfield(L, 'contact_force') && ~isempty(L.contact_force), r.cf = L.contact_force; end
end

function Y = stack_normal(yc)
    Y = [];
    for f = fieldnames(yc)'
        Y = [Y; yc.(f{1}).normal]; %#ok<AGROW>
    end
end

function g = gre_win(A, B, T)
    ka = A.t <= T + 1e-12; kb = B.t <= T + 1e-12;
    g = 100 * norm(A.Y(:, ka) - B.Y(:, kb), 'fro') / norm(A.Y(:, ka), 'fro');
end

function e = err_t(A, B)
% Instantaneous error over the common part of the two runs, normalised on the
% maximum of the reference: the quantity whose first crossing of tol is t_1.
    n = min(numel(A.t), numel(B.t));
    e = sqrt(sum((A.Y(:, 1:n) - B.Y(:, 1:n)).^2, 1)) / max(sqrt(sum(A.Y(:, 1:n).^2, 1)));
end

function t1 = t_track(A, B, tol)
    e = err_t(A, B);
    k = find(e > tol, 1);
    if isempty(k), t1 = 1e6 * A.t(numel(e)); else, t1 = 1e6 * A.t(k); end
end

function e = impulse_err(cfA, cfB, T)
    IA = node_impulse(cfA, T); IB = node_impulse(cfB, T);
    e = 100 * norm(IB - IA) / norm(IA);
end

function I = node_impulse(cf, T)
    t = cf.t(:)'; dt = t(2) - t(1);
    I = dt * full(sum(cf.F(:, t <= T + 1e-12), 2));
end

function plot_err(ax, A, B, ls, c, name)
    e = err_t(A, B);
    plot(ax, 1e6 * A.t(1:numel(e)), max(100 * e, 1e-6), ls, 'Color', c, 'LineWidth', 1.1, ...
        'DisplayName', name);
end

function finish_track(ax, ttl, fs, last)
    yline(ax, 1, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    set(ax, 'YScale', 'log', 'YTick', 10.^(-4:2), 'XLim', [0 15]);
    ylim(ax, [1e-4 3e2]);
    ylabel(ax, 'Error$(t)$ [\%]', 'Interpreter', 'latex');
    if last, xlabel(ax, 'Time [$\mu$s]', 'Interpreter', 'latex'); else, set(ax, 'XTickLabel', []); end
    title(ax, ttl, 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    legend(ax, 'Interpreter', 'latex', 'FontSize', fs - 1, 'Location', 'eastoutside', 'Box', 'off');
    style_ax(ax, fs);
    ax.XGrid = 'on';
end

function pad_log(ax)
% Log axes are fitted tight to the data: widen them so the markers on the
% edges (and the reference lines) are not clipped.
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
