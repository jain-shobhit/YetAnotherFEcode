%% =====================================================================
%  INTRODUCTORY FIGURE - how tracking time and GRE are read on one impact history
%
%  V2 at 45 deg, m = 50, one contact node of interface R (the one with the
%  largest penetration). Three panels with the same time axis:
%    (a) the trajectories (FOM, MT, CB, RM) and the two windows T_w of the GRE
%        plots, short (dark band) and long (light band)
%    (b) tracking time, shown for ONE method (RM): e(t) crosses 1 % and 10 %
%        for good at T_1 and T_10; the bars are the tracking times
%    (c) GRE, same method: the whole e(t) history of a window is summarised by
%        one number (horizontal segment), for the short window, the long one
%        and the whole interval shown
%  Definitions as in test_04_postProcessing / test_04_cmsFigure (contact DOFs
%  along the face direction, hold fraction 1 %).
%  Output: figures/intro_tracking_gre.{pdf,png}
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
folder = 'Campaign2D_B15F_V5_dir045_m50';
phi = 50; face = 'R';
t_end = 150e-6;
T_w = [50 100 150] * 1e-6;          % short, long, whole interval
thr = [1 10];
out_dir = fullfile(test_root, 'figures');
fs = 8;
keys = {'MT', 'CB', 'RM'};
col = struct('MT', [0.165 0.471 0.839], 'CB', [0.922 0.408 0.204], 'RM', [0.106 0.686 0.478]);
fn  = struct('MT', sprintf('ROM_MTGA_Phi%03d_Q1000_K10.mat', phi), ...
             'CB', sprintf('ROM_CBGA_Phi%03d_Q1000_K10.mat', phi), ...
             'RM', sprintf('ROM_RubinGA_Phi%03d_Q1000_K10.mat', phi));
ax_dir = {'X', 'Y'};
c_dark = col.RM; c_light = 0.5 * col.RM + 0.5;          % 1 % / 10 %: method colour, dark and light (as in the bar figures)
b_short = [0.86 0.86 0.86]; b_long = [0.94 0.94 0.94];     % bands of the windows

%% --- Data -------------------------------------------------------------
d = fullfile(test_root, 'results', 'THESIS', folder);
C = load(fullfile(d, 'run_config.mat'), 'Interfaces', 'active_labels');
F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'), 't', 'y_contact');
t = F.t(:)'; keep = t <= t_end + 1e-12; tu = 1e6 * t(keep);
Yf = stack_dir(F.y_contact, C, ax_dir);
nf = max(sqrt(sum(Yf .^ 2, 1)));
g = C.Interfaces.(face).gap_nodes(:);
[~, n] = max(max(F.y_contact.(face).normal(:, keep) - g, [], 2));
R = struct();
for k = keys, R.(k{1}) = load(fullfile(d, fn.(k{1})), 'y_contact'); end
Yr = stack_dir(R.RM.y_contact, C, ax_dir);
e  = 100 * sqrt(sum((Yf - Yr) .^ 2, 1)) / nf;
Eo = struct();
for k = {'MT', 'CB'}
    Eo.(k{1}) = 100 * sqrt(sum((Yf - stack_dir(R.(k{1}).y_contact, C, ax_dir)) .^ 2, 1)) / nf;
end
Gc = struct();                      % GRE accumulated on [0, T_w], T_w running
for k = keys
    Gc.(k{1}) = 100 * sqrt(cumsum(sum((Yf - stack_dir(R.(k{1}).y_contact, C, ax_dir)) .^ 2, 1)) ./ cumsum(sum(Yf .^ 2, 1)));
end
evalc('trk = rom_tracking_time(t, e, thr, ''HoldFraction'', 0.01);');
T = 1e6 * trk.T;
gre = nan(1, 3);
for w = 1:3
    kw = t <= T_w(w) + 1e-12;
    gre(w) = 100 * norm(Yf(:, kw) - Yr(:, kw), 'fro') / norm(Yf(:, kw), 'fro');
end
fprintf('RM: T_1 = %.2f us, T_10 = %.2f us, GRE = %s %%\n', T, mat2str(gre, 3));

for show_all = [false true]
out_name = ternary(show_all, 'intro_tracking_gre_all', 'intro_tracking_gre');
%% --- Figure -----------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17 13.5]);
tl = tiledlayout(fig, 7, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
tw = 1e6 * T_w;

% (a) trajectories and windows
ax1 = nexttile(tl, [2 1]); hold(ax1, 'on');
yl = [-6.5 7];
band(ax1, tw(2), yl, b_long); band(ax1, tw(1), yl, b_short);
yline(ax1, 1e6 * g(n), '-', 'Color', [0.72 0.72 0.72], 'LineWidth', 1.6, 'HandleVisibility', 'off');
plot(ax1, tu, 1e6 * F.y_contact.(face).normal(n, keep), '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 1.7, 'DisplayName', 'FOM');
for k = keys
    plot(ax1, tu, 1e6 * R.(k{1}).y_contact.(face).normal(n, keep), '-', 'Color', col.(k{1}), 'LineWidth', 1.1, 'DisplayName', k{1});
end
ylim(ax1, yl);
ylabel(ax1, '$u_x^{\mathrm{R}}$ [$\mu$m]', 'Interpreter', 'latex');
title(ax1, '(a) one node of the right wall', 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
text(ax1, tw(1) / 2, 6.6, 'short $T_w$', 'Interpreter', 'latex', 'FontSize', fs, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
text(ax1, mean(tw(1:2)), 6.6, 'long $T_w$', 'Interpreter', 'latex', 'FontSize', fs, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');

% (b) tracking time, RM only
ax2 = nexttile(tl, [3 1]); hold(ax2, 'on');
if show_all, for k = {'MT', 'CB'}, plot(ax2, tu, max(Eo.(k{1})(keep), 1e-8), '-', 'Color', col.(k{1}), 'LineWidth', 1.0); end, end
ep = e(keep); fprintf('e(t) first samples: %s\n', mat2str(ep(1:6), 3));
ep = max(ep, 1e-8);                                    % e(0) = 0 cannot be drawn on a log axis
plot(ax2, tu, ep, '-', 'Color', col.RM, 'LineWidth', 1.3);
for q = 1:2
    c = ternary(q == 1, c_dark, c_light);
    yline(ax2, thr(q), '-', 'Color', c, 'LineWidth', 0.9, 'HandleVisibility', 'off');
    text(ax2, ternary(q == 1, 30, 2), thr(q) * ternary(q == 1, 0.7, 1.3), sprintf('%d\\,\\%%', thr(q)), 'Interpreter', 'latex', 'FontSize', fs, 'Color', c, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', ternary(q == 1, 'top', 'bottom'));
    % tracking time drawn as a dimension line (technical-drawing style):
    % extension lines at t = 0 and t = T, double arrow between them, value above
    yb = ternary(q == 1, 1e-7, 3e-6);
    plot(ax2, [T(q) T(q)], [yb / 3, thr(q)], '-', 'Color', c, 'LineWidth', 1.0);      % extension line from the crossing
    plot(ax2, [0 0], [yb / 3, yb * 3], '-', 'Color', c, 'LineWidth', 1.0);            % extension line at t = 0
    plot(ax2, T(q), thr(q), 'o', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 5.5);
    plot(ax2, [0 T(q)], [yb yb], '-', 'Color', c, 'LineWidth', 1.3);
    plot(ax2, 0, yb, '<', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 5.5);
    plot(ax2, T(q), yb, '>', 'Color', c, 'MarkerFaceColor', c, 'MarkerSize', 5.5);
    text(ax2, T(q) / 2, yb * 1.5, sprintf('within %d\\,\\%%: $%.0f\\,\\mu$s', thr(q), T(q)), 'Interpreter', 'latex', ...
        'FontSize', fs, 'Color', c, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
set(ax2, 'YScale', 'log', 'YTick', 10.^(-4:2:2), 'YMinorGrid', 'off', 'YMinorTick', 'off'); ylim(ax2, [8e-9 3e2]);
ylabel(ax2, '$e(t)$ [\%]', 'Interpreter', 'latex');
title(ax2, ternary(show_all, '(b) error at each instant; tracking time of RM', '(b) RM: error at each instant and tracking time'), 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');

% (c) GRE, RM only
ax3 = nexttile(tl, [2 1]); hold(ax3, 'on');
yl3 = [1e-3 3e2];
band(ax3, tw(2), yl3, b_long); band(ax3, tw(1), yl3, b_short);
if show_all, for k = {'MT', 'CB'}, plot(ax3, tu, Gc.(k{1})(keep), '-', 'Color', col.(k{1}), 'LineWidth', 1.0); end, end
plot(ax3, tu, Gc.RM(keep), '-', 'Color', col.RM, 'LineWidth', 1.3);
for w = 1:3
    plot(ax3, tw(w), gre(w), 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 4.5);
    text(ax3, tw(w) - 2, gre(w) * 1.6, sprintf('GRE $= %s\\,\\%%$', num(gre(w))), 'Interpreter', 'latex', 'FontSize', fs - 1, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'BackgroundColor', 'w', 'Margin', 0.5);
end
set(ax3, 'YScale', 'log', 'YTick', 10.^(-2:2:2), 'YMinorGrid', 'off', 'YMinorTick', 'off'); ylim(ax3, yl3);
ylabel(ax3, 'GRE on $[0,T_w]$ [\%]', 'Interpreter', 'latex');
xlabel(ax3, 'Time, or window length $T_w$ [$\mu$s]', 'Interpreter', 'latex');
title(ax3, ternary(show_all, '(c) GRE of the window $[0,T_w]$, as $T_w$ grows', '(c) RM: GRE of the window $[0,T_w]$, as $T_w$ grows'), 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');

for a = [ax1 ax2 ax3]
    a.TitleHorizontalAlignment = 'left';
    set(a, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
    if ~isempty(a.Toolbar), a.Toolbar.Visible = 'off'; end
end
set([ax1 ax2], 'XTickLabel', []);
linkaxes([ax1 ax2 ax3], 'x'); xlim(ax3, [0 tu(end)]);
lg = legend(ax1, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off', 'NumColumns', 4);
lg.ItemTokenSize = [14 6]; lg.Location = 'northoutside';
base = fullfile(out_dir, out_name);
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [base '.png'], 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', base);

close(fig);
end

%% =====================================================================
function band(ax, x1, yl, c)
% Shaded window [0, x1].
    patch(ax, [0 x1 x1 0], [yl(1) yl(1) yl(2) yl(2)], c, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function s = num(v)
    if v >= 9.95, s = sprintf('%.0f', v); elseif v >= 0.995, s = sprintf('%.1f', v); else, s = sprintf('%.2f', v); end
end

function Y = stack_dir(yc, C, ax_dir)
% Contact DOFs along the direction of each face (as in test_04_postProcessing).
    Y = [];
    for f = C.active_labels(:)'
        Y = [Y; yc.(f{1}).(ax_dir{C.Interfaces.(f{1}).dir})]; %#ok<AGROW>
    end
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
