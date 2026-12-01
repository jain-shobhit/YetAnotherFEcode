%% =====================================================================
%  10 us FIGURE AGAINST THE FOM - 3D accelerometer, fine mesh, case F1
%
%  MT m = 500, RM-IR and RM-IR-SC at m = 500, n_L = 87, run to 10 us
%  (test_05_campaignFine10us, results/THESIS/CampaignFine_F1_10us), against
%  the FOM (FOMGA_Q5_K0.000643.mat in CampaignFine_F1, 10 us, 9 impacts).
%  RM m = 500 is drawn on the 0-5 us it covers.
%
%    campFine10_track  (a) e(t) on all contact nodes over 0-10 us, FOM
%                          impacts shaded and numbered;
%                      (b) impulse per node error impact by impact;
%                      (c) shift of the impact start or end, impact by impact
%    campFine10_transient  displacement along z (up positive, one scale for
%                          all panels) of the most penetrating node of each
%                          face over 0-10 us, as campFineFOM_transient, and
%                          e(t) on all contact nodes
%
%  Impact k of the FOM: a maximal run of steps with a node in contact, runs
%  closer than 100 ns merged. Each impact owns the time up to the middle of
%  the gaps to its neighbours, so every impulse of a ROM falls in one
%  window, also when its impact is early or late. (b): relative 2-norm of the
%  difference of the per-node impulses in the window. (c): the larger of the
%  shifts of the first and of the last contact step of the ROM in the window
%  against the FOM impact; below h it is drawn at h.
%
%  Step resolution, dotted in (a): RM-IR-SC n_L = 87 at 0.125 against
%  0.0625 ns. Over 0-10 us from CampaignFine_F1_10us_h0625
%  (test_05_campaignFine10usCheck) when that run is there, else over 0-5 us
%  from CampaignFine_F1/h_check.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);
d5      = fullfile(test_root, 'results', 'THESIS', 'CampaignFine_F1');
d10     = fullfile(test_root, 'results', 'THESIS', 'CampaignFine_F1_10us');
d10h    = fullfile(test_root, 'results', 'THESIS', 'CampaignFine_F1_10us_h0625');
fig_dir = fullfile(test_root, 'figures');

tex   = 'F, $10^6$ g';
k_tag = '0.000643';
h_int = 0.125e-9;
rom_name = @(model, m) sprintf('ROM_%sGA_Phi%03d_Q5_K%s.mat', model, m, k_tag);
ir_name  = @(sc, m, n) sprintf('ROM_RubinIRG%sGA_Phi%03d_CC%03d_Q5_K%s.mat', ...
                               ternary(sc, 'SC', ''), m, n, k_tag);

sty.MT = struct('c', [0.165 0.471 0.839], 'name', 'MT $m = 500$');
sty.IR = struct('c', [0.922 0.408 0.204], 'name', 'RM-IR $n_L = 87$');
sty.SC = struct('c', [0.384 0.314 0.839], 'name', 'RM-IR-SC $n_L = 87$');
sty.RM = struct('c', [0.106 0.686 0.478], 'name', 'RM $m = 500$ (0--5 $\mu$s)');
c_h = [0.1 0.1 0.1];
fs = 8;
keys = {'MT', 'IR', 'SC'};
files.MT = fullfile(d10, rom_name('MT', 500));
files.IR = fullfile(d10, ir_name(false, 500, 87));
files.SC = fullfile(d10, ir_name(true, 500, 87));

%% --- 1. FOM and its impacts --------------------------------------------------
R = load_run(fullfile(d5, sprintf('FOMGA_Q5_K%s.mat', k_tag)));
T = R.t(end);
tc = R.cf.t(:)';
[gs, ge] = impacts(R.cf);
nI = numel(gs);
bnd = [0, (tc(ge(1:end-1)) + tc(gs(2:end))) / 2, T + 1];   % window of each impact
IF = window_impulses(R.cf, bnd);
R = rmfield(R, 'cf');
fprintf('FOM: %d impacts in %.1f us\n', nI, 1e6 * T);

%% --- 2. ROMs: e(t) and impact by impact ---------------------------------------
for k = keys
    B = load_run(files.(k{1}));
    E.(k{1}) = err_t(R, B);
    IB = window_impulses(B.cf, bnd);
    tb = B.cf.t(:)'; act = full(any(B.cf.F ~= 0, 1));
    imp.(k{1}) = 100 * vecnorm(IB - IF) ./ vecnorm(IF);
    sh = nan(1, nI);
    for i = 1:nI
        j = find(act & tb >= bnd(i) & tb < bnd(i+1));
        if ~isempty(j)
            sh(i) = max(abs([tb(j(1)) - tc(gs(i)), tb(j(end)) - tc(ge(i))]));
        end
    end
    shift.(k{1}) = sh;
    Yc.(k{1}) = B.yc;
    clear B
end
B = load_run(fullfile(d5, rom_name('Rubin', 500)));
E.RM = err_t(R, B);
Yc.RM = B.yc; Yc.FOM = R.yc;
clear B
% step resolution
nm = ir_name(true, 500, 87);
if isfile(fullfile(d10h, nm))
    H1 = load_run(files.SC); H2 = load_run(fullfile(d10h, nm));
else
    H1 = load_run(fullfile(d5, 'h_check', 'h0125', nm));
    H2 = load_run(fullfile(d5, 'h_check', 'h0625', nm));
end
E.h = err_t(H2, rmfield(H1, 'cf'));
clear H1 H2

fprintf('\n%-6s', 'impact'); fprintf('%8d', 1:nI); fprintf('\n');
for k = keys
    fprintf('%-6s', k{1}); fprintf('%8.1f', imp.(k{1})); fprintf('   impulse [%%]\n');
    fprintf('%-6s', ''); fprintf('%8.1f', 1e9 * shift.(k{1})); fprintf('   shift [ns]\n');
end

%% --- 3. campFine10_track ---------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 12]);
tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) e(t)
ax = nexttile(tl, [1 2]); hold(ax, 'on');
yl = [1e-4 1e2];
for i = 1:nI
    patch(ax, 1e6 * [tc(gs(i)) tc(ge(i)) tc(ge(i)) tc(gs(i))], yl([1 1 2 2]), [0.90 0.90 0.90], ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    text(ax, 1e6 * (tc(gs(i)) + tc(ge(i))) / 2, 2e-4, sprintf('%d', i), 'FontSize', fs - 1, ...
        'HorizontalAlignment', 'center', 'Interpreter', 'latex', 'Color', [0.35 0.35 0.35]);
end
th = 1e6 * R.t;
plot(ax, th(1:numel(E.h)), max(100 * E.h, 1e-6), ':', 'Color', c_h, 'LineWidth', 1.4, ...
    'DisplayName', 'step resolution ($n_L = 87$, $h$ against $h/2$)');
plot(ax, th(1:numel(E.RM)), max(100 * E.RM, 1e-6), '-', 'Color', sty.RM.c, 'LineWidth', 1.1, ...
    'DisplayName', sty.RM.name);
for k = keys
    plot(ax, th(1:numel(E.(k{1}))), max(100 * E.(k{1}), 1e-6), '-', 'Color', sty.(k{1}).c, ...
        'LineWidth', 1.1, 'DisplayName', sty.(k{1}).name);
end
yline(ax, 1, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
set(ax, 'YScale', 'log', 'YTick', 10.^(-4:2), 'XLim', [0 1e6 * T], 'XTick', 0:10);
ylim(ax, yl);
ylabel(ax, '$e(t)$ [\%]', 'Interpreter', 'latex');
xlabel(ax, 'Time [$\mu$s]', 'Interpreter', 'latex');
title(ax, '(a) error on all contact nodes, against FOM; FOM impacts shaded', ...
    'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
    'Box', 'off', 'NumColumns', 3);
lg.Layout.Tile = 'north';
style_ax(ax, fs); ax.XGrid = 'on';
set(ax, 'YMinorGrid', 'off', 'YMinorTick', 'off');

% (b) impulse per node, (c) shift, impact by impact
P = {'(b) impulse per node, impact by impact', 'Impulse per node [\%]', imp, 1, [1e-2 1e3]
     '(c) shift of impact start or end', 'Shift [ns]', shift, 1e9, [0.1 1e3]};
for ip = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    V = cell2mat(cellfun(@(k) P{ip, 3}.(k)(:) * P{ip, 4}, keys, 'Uni', 0));
    miss = isnan(V);                               % the ROM has no contact in that window
    if ip == 2, V(~miss) = max(V(~miss), 1e9 * h_int); end
    b = bar(ax, V, 'grouped', 'BarWidth', 0.8, 'EdgeColor', 'none', 'BaseValue', P{ip, 5}(1));
    for s = 1:numel(keys)
        b(s).FaceColor = sty.(keys{s}).c; b(s).HandleVisibility = 'off';
        for q = find(miss(:, s))'
            text(ax, b(s).XEndPoints(q), P{ip, 5}(1) * 1.4, 'no impact', 'Rotation', 90, 'FontSize', fs - 2, ...
                'HorizontalAlignment', 'left', 'Color', sty.(keys{s}).c, 'Interpreter', 'latex');
        end
    end
    if ip == 1
        yline(ax, 10, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    else
        yline(ax, 1e9 * h_int, '--', '$h$', 'Color', [0.4 0.4 0.4], 'Interpreter', 'latex', ...
            'FontSize', fs - 1, 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
    end
    set(ax, 'YScale', 'log', 'XTick', 1:nI, 'YTick', 10.^(-2:3));
    xlim(ax, [0.4 nI + 0.6]); ylim(ax, P{ip, 5});
    xlabel(ax, 'FOM impact', 'Interpreter', 'latex');
    ylabel(ax, P{ip, 2}, 'Interpreter', 'latex');
    title(ax, P{ip, 1}, 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    style_ax(ax, fs);
end
title(tl, sprintf('%s, fine mesh, $m = 500$, $h = 0.125$ ns, against FOM over 10 $\\mu$s', tex), ...
    'Interpreter', 'latex', 'FontSize', fs);
save_fig(fig, fullfile(fig_dir, 'campFine10_track'));

%% --- 4. campFine10_transient ------------------------------------------------------
% As campFineFOM_transient (test_05_campaignFineFOMFigures), over 0-10 us.
C = load(fullfile(d10, 'run_config.mat'), 'Interfaces');
Pt.FOM = {'FOM (reference)',            [0.10 0.10 0.10],    '-',  1.8};
Pt.RM  = {'RM, $m = 500$ (0--5 $\mu$s)', sty.RM.c,           '-',  1.2};
Pt.MT  = {'MT, $m = 500$',              sty.MT.c,            '-',  1.2};
Pt.IR  = {'RM-IR',                      [0.58 0.24 0.69],    '--', 1.6};
Pt.SC  = {'RM-IR-SC',                   [0.70 0.05 0.10],    '--', 1.6};
kt = {'FOM', 'RM', 'MT', 'IR', 'SC'};
stops = {'A', 'B', 'C', 'D'}; sides = {'top', 'bot'};
panel = 'abcdefghi';

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 19]);
tl = tiledlayout(fig, numel(stops) + 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
axs = gobjects(0);
for i = 1:numel(stops)
    for j = 1:numel(sides)
        f = sprintf('stop_%s_%s', stops{i}, sides{j});
        g = C.Interfaces.(f).gap_nodes(:);
        [~, n] = max(max(Yc.FOM.(f).normal - g, [], 2));
        ax = nexttile(tl); hold(ax, 'on'); axs(end+1) = ax; %#ok<SAGROW>
        sg = ternary(strcmp(sides{j}, 'bot'), -1, 1);   % normal points to the stopper: down on the lower face
        yline(ax, sg * g(n), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0, 'HandleVisibility', 'off');
        for k = kt
            p = Pt.(k{1}); y = Yc.(k{1}).(f).normal(n, :);
            plot(ax, th(1:numel(y)), sg * y, p{3}, 'Color', p{2}, 'LineWidth', p{4}, ...
                'DisplayName', p{1}, 'HandleVisibility', ternary(numel(axs) == 1, 'on', 'off'));
        end
        if j == 1, ylabel(ax, '$u_z$ [$\mu$m]', 'Interpreter', 'latex'); end
        title(ax, sprintf('(%s) stop %s, %s', panel(numel(axs)), stops{i}, sides{j}), ...
            'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        v = [sg * Yc.FOM.(f).normal(n, :), sg * g(n)];
        yl = [min(v) max(v)];
        ylim(ax, yl + 0.04 * diff(yl) * [-1 1]);
        if i == numel(stops), xlabel(ax, 'Time [$\mu$s]', 'Interpreter', 'latex'); end
    end
end
yl = cell2mat(arrayfun(@(a) ylim(a), axs(:), 'UniformOutput', false));
set(axs, 'YLim', [min(yl(:, 1)) max(yl(:, 2))]);      % all displacement panels on the same scale
ax = nexttile(tl, [1 2]); hold(ax, 'on'); axs(end+1) = ax;
for k = kt(2:end)
    plot(ax, th(1:numel(E.(k{1}))), max(100 * E.(k{1}), 1e-6), '-', 'Color', Pt.(k{1}){2}, ...
        'LineWidth', 1.2, 'HandleVisibility', 'off');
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
        'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'XTick', 0:10);
    if ~isempty(a.Toolbar), a.Toolbar.Visible = 'off'; end
end
linkaxes(axs, 'x'); xlim(axs(end), [0 1e6 * T]);
lg = legend(axs(1), 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
    'Box', 'off', 'NumColumns', 5);
lg.Layout.Tile = 'north';
title(tl, sprintf('%s, fine mesh, $m = 500$, $n_L = 87$, 10 $\\mu$s', tex), 'Interpreter', 'latex', 'FontSize', fs);
save_fig(fig, fullfile(fig_dir, 'campFine10_transient'));

%% =====================================================================
function r = load_run(p)
    L = load(p, 't', 'y_contact', 'contact_force');
    r.t  = L.t(:)';
    r.Y  = stack_normal(L.y_contact);
    r.cf = L.contact_force;
    r.yc = L.y_contact;
end

function Y = stack_normal(yc)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).normal]; %#ok<AGROW>
    end
end

function e = err_t(A, B)
    n = min(numel(A.t), numel(B.t));
    e = sqrt(sum((A.Y(:, 1:n) - B.Y(:, 1:n)).^2, 1)) / max(sqrt(sum(A.Y(:, 1:n).^2, 1)));
end

function [gs, ge] = impacts(cf)
% Maximal runs of steps with a node in contact, merged when closer than 100 ns.
    t = cf.t(:)'; on = full(any(cf.F ~= 0, 1));
    e = diff([0 on 0]); s = find(e == 1); f = find(e == -1) - 1;
    keep = [true, (t(s(2:end)) - t(f(1:end-1))) > 100e-9];
    gs = s(keep); ge = [f(find(keep(2:end))) f(end)];
end

function W = window_impulses(cf, bnd)
    t = cf.t(:)'; dt = t(2) - t(1);
    W = zeros(size(cf.F, 1), numel(bnd) - 1);
    for i = 1:numel(bnd) - 1
        W(:, i) = dt * full(sum(cf.F(:, t >= bnd(i) & t < bnd(i+1)), 2));
    end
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
