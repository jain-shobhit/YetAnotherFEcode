%% =====================================================================
%  THESIS FIGURES - 2D benchmark, FOM vs MT / CB / Rubin
%
%  Print versions of three results of one campaign, in the same style as
%  test_04_meshFigure (LaTeX labels, 8 pt at final size, vector PDF):
%
%    conv_phi_<tag>      GRE over the whole run against the number of modes
%    pareto_<tag>        GRE against the online CPU time, FOM cost marked
%    history_<tag>       time history on the two bumpstops that engage (R, T)
%                        at one phi, with GRE(t) underneath
%
%  The numbers come from the results folder only: summary_full.csv, written
%  by test_04_postProcessing, for the first two, and the .mat files for the
%  third. Run the post-processing on the folder first.
%
%  Only the runs WITHOUT interface reduction are used: they are the ones that
%  compare the three methods on equal terms.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
run_name  = 'archive_2026-10-18/Shock_100000g_5.0e-05s_genalpha_2026-10-16_23-53';
fig_tag   = '2D_genalpha';         % suffix of the output files
phi_hist  = 100;                   % phi of the time history
methods   = {'MT', 'CB', 'Rubin'};
faces_h   = {'R', 'T'};            % bumpstops that engage in this run
out_dir   = fullfile(test_root, 'figures');

% One colour and one marker per method, fixed whatever is plotted: slots 1-3
% of the categorical palette (blue, orange, aqua), which stay distinguishable
% pairwise also under colour-vision deficiency. The marker is the second
% encoding, so the figures survive a black-and-white print.
style.MT    = struct('color', [0.165 0.471 0.839], 'marker', '^', 'line', '-');
style.CB    = struct('color', [0.922 0.408 0.204], 'marker', 's', 'line', '-');
style.Rubin = struct('color', [0.106 0.686 0.478], 'marker', 'o', 'line', '-');
col_fom  = [0.10 0.10 0.10];
col_wall = [0.45 0.45 0.45];

fs = 8;                            % font size at final size [pt]

%% --- Data -------------------------------------------------------------
run_dir = fullfile(test_root, 'results', run_name);
T = readtable(fullfile(run_dir, 'summary_full.csv'), 'TextType', 'string');
T = T(T.n_cc == 0, :);             % no interface reduction

fom_file = dir(fullfile(run_dir, 'FOM*_Q*.mat'));
if numel(fom_file) ~= 1
    error('FIG:FOM', 'Expected exactly one FOM file in %s, found %d.', run_dir, numel(fom_file));
end
fom  = load(fullfile(run_dir, fom_file.name));
sfx  = regexp(fom_file.name, '^FOM([A-Z]*)_', 'tokens', 'once');  sfx = sfx{1};
cfgR = load(fullfile(run_dir, 'run_config.mat'));

if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% --- Figure 1: convergence in phi -------------------------------------
fig1 = new_figure(8, 6.2);
ax = axes(fig1); hold(ax, 'on');
for m = 1:numel(methods)
    s   = style.(methods{m});
    sel = T.method == methods{m};
    [phi, o] = sort(T.phi(sel));
    g = T.gre_full(sel);  g = g(o);
    plot(ax, phi, g, s.line, 'Color', s.color, 'LineWidth', 1.2, ...
        'Marker', s.marker, 'MarkerSize', 5, 'MarkerFaceColor', s.color, ...
        'DisplayName', methods{m});
end
set(ax, 'YScale', 'log', 'XTick', unique(T.phi));
xlim(ax, [min(T.phi) - 20, max(T.phi) + 20]);
ylim(ax, [1e-2 1e2]);
xlabel(ax, 'Retained modes $\phi$', 'Interpreter', 'latex');
ylabel(ax, 'GRE [\%]', 'Interpreter', 'latex');
legend(ax, 'Location', 'southwest', 'Interpreter', 'latex', 'FontSize', fs, 'Box', 'off');
style_axes(ax, fs);
export_figure(fig1, fullfile(out_dir, ['conv_phi_' fig_tag]));

%% --- Figure 2: accuracy against online cost ---------------------------
fig2 = new_figure(8, 6.2);
ax = axes(fig2); hold(ax, 'on');
for m = 1:numel(methods)
    s   = style.(methods{m});
    sel = T.method == methods{m};
    [cpu, o] = sort(T.cpu(sel));
    g   = T.gre_full(sel);  g = g(o);
    phi = T.phi(sel);       phi = phi(o);
    plot(ax, cpu, g, s.line, 'Color', s.color, 'LineWidth', 1.2, ...
        'Marker', s.marker, 'MarkerSize', 5, 'MarkerFaceColor', s.color, ...
        'DisplayName', methods{m});
    % phi next to each point, in text ink rather than the series colour
    for k = 1:numel(phi)
        text(ax, cpu(k) * 1.10, g(k) * 1.35, sprintf('%d', phi(k)), 'Interpreter', 'latex', ...
            'FontSize', fs - 1, 'Color', [0.32 0.32 0.31], ...
            'VerticalAlignment', 'bottom');
    end
end
xline(ax, fom.cpu_time, ':', 'Color', col_fom, 'LineWidth', 1.0, ...
    'HandleVisibility', 'off');
text(ax, fom.cpu_time / 1.06, 1, sprintf('FOM, %.0f s', fom.cpu_time), ...
    'Interpreter', 'latex', 'FontSize', fs - 1, 'Rotation', 90, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
set(ax, 'XScale', 'log', 'YScale', 'log');
xlim(ax, [5 3e3]); ylim(ax, [1e-2 1e2]);
xlabel(ax, 'Online CPU time [s]', 'Interpreter', 'latex');
ylabel(ax, 'GRE [\%]', 'Interpreter', 'latex');
legend(ax, 'Location', 'southwest', 'Interpreter', 'latex', 'FontSize', fs, 'Box', 'off');
style_axes(ax, fs);
export_figure(fig2, fullfile(out_dir, ['pareto_' fig_tag]));

%% --- Figure 3: time history at phi_hist -------------------------------
t_us = 1e6 * fom.t(:)';
rom  = struct();
for m = 1:numel(methods)
    f = fullfile(run_dir, sprintf('ROM_%s%s_Phi%03d_Q%g_K%g.mat', methods{m}, sfx, ...
        phi_hist, fom.Q, fom.k_mult));
    rom.(methods{m}) = load(f, 'y_contact', 't');
    if numel(rom.(methods{m}).t) ~= numel(fom.t)
        error('FIG:Grid', '%s is not on the FOM output grid.', f);
    end
end

fig3 = new_figure(16, 11);
tl = tiledlayout(fig3, numel(faces_h) + 1, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
panel = 'abcdefgh';
axs = gobjects(numel(faces_h) + 1, 1);

for i = 1:numel(faces_h)
    lbl = faces_h{i};
    I   = cfgR.Interfaces.(lbl);
    g_n = I.gap_nodes(:);
    % The node that governs the contact force: deepest FOM penetration.
    [~, n] = max(max(fom.y_contact.(lbl).normal - g_n, [], 2));

    axs(i) = nexttile(tl); hold(axs(i), 'on');
    yline(axs(i), 1e6 * g_n(n), '--', 'Color', col_wall, 'LineWidth', 1.0, ...
        'DisplayName', 'Wall');
    plot(axs(i), t_us, 1e6 * fom.y_contact.(lbl).normal(n, :), '-', ...
        'Color', col_fom, 'LineWidth', 1.6, 'DisplayName', 'FOM');
    for m = 1:numel(methods)
        s = style.(methods{m});
        plot(axs(i), t_us, 1e6 * rom.(methods{m}).y_contact.(lbl).normal(n, :), '--', ...
            'Color', s.color, 'LineWidth', 1.1, 'DisplayName', methods{m});
    end
    ylabel(axs(i), sprintf('$u_n^{\\mathrm{%s}}$ [$\\mu$m]', lbl), 'Interpreter', 'latex');
    title(axs(i), sprintf('(%s) bumpstop %s, $g = %.1f\\,\\mu$m', ...
        panel(i), lbl, 1e6 * g_n(n)), 'Interpreter', 'latex', ...
        'FontSize', fs, 'FontWeight', 'normal');
    axs(i).TitleHorizontalAlignment = 'left';
    set(axs(i), 'XTickLabel', []);
    style_axes(axs(i), fs);
end

% GRE(t): all contact DOFs, normalised on the largest FOM norm of the run,
% exactly as in test_04_postProcessing.
axs(end) = nexttile(tl); hold(axs(end), 'on');
Yf = stack_contact(fom.y_contact);
for m = 1:numel(methods)
    s  = style.(methods{m});
    Yr = stack_contact(rom.(methods{m}).y_contact);
    gt = 100 * sqrt(sum((Yf - Yr).^2, 1)) / max(sqrt(sum(Yf.^2, 1)));
    plot(axs(end), t_us, gt, '-', 'Color', s.color, 'LineWidth', 1.1, ...
        'HandleVisibility', 'off');
end
set(axs(end), 'YScale', 'log', 'YTick', 10.^(-3:2), 'YMinorGrid', 'off');
ylim(axs(end), [1e-3 1e2]);
ylabel(axs(end), 'GRE$(t)$ [\%]', 'Interpreter', 'latex');
xlabel(axs(end), 'Time [$\mu$s]', 'Interpreter', 'latex');
title(axs(end), sprintf('(%s) error on all contact nodes', panel(numel(faces_h) + 1)), ...
    'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
axs(end).TitleHorizontalAlignment = 'left';
style_axes(axs(end), fs);

linkaxes(axs, 'x');
xlim(axs(end), [t_us(1) t_us(end)]);
lg = legend(axs(1), 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off');
lg.Layout.Tile = 'north';
export_figure(fig3, fullfile(out_dir, sprintf('history_phi%03d_%s', phi_hist, fig_tag)));

fprintf('Figures written to %s\n', out_dir);

%% =====================================================================
function fig = new_figure(w_cm, h_cm)
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 w_cm h_cm]);
end

function style_axes(ax, fs)
    set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', ...
        'Layer', 'top', 'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', ...
        'GridAlpha', 0.12, 'MinorGridAlpha', 0.06, 'TickLength', [0.012 0.012]);
    if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
end

function export_figure(fig, base)
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [base '.png'], 'Resolution', 300);
    fprintf('  %s.{pdf,png}\n', base);
end

function Y = stack_contact(yc)
% X and Y components of every contact node, faces in a fixed order.
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).X; yc.(f{1}).Y]; %#ok<AGROW>
    end
end
