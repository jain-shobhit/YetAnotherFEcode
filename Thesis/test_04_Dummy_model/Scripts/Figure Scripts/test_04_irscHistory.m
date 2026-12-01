%% =====================================================================
%  IR vs IR+SC TIME HISTORY - one configuration, one method, one n_cc
%
%  FOM, the same ROM with the whole interface, and the interface reduced to
%  n_cc modes without (IR) and with the static correction (IR+SC). Top
%  panels: displacement towards the wall of the node that penetrates most in
%  the FOM, on the faces listed in faces_h; bottom: GRE(t) on all the contact
%  nodes. Same style as test_04_thesisFigures.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

run_name = 'Campaign2D_B15_V5_dir045';
method   = 'Rubin';
phi      = 50;
n_cc     = 16;
faces_h  = {'R', 'B'};
t_end    = 150e-6;                 % shown window [s]
out      = fullfile(test_root, 'figures', sprintf('irsc_history_%s_%s_cc%03d', ...
    erase(run_name, 'Campaign2D_'), method, n_cc));

col.FOM  = [0.10 0.10 0.10];
col.full = [0.55 0.55 0.55];
col.IR   = [0.922 0.408 0.204];
col.SC   = [0.165 0.471 0.839];
fs = 8;

d = fullfile(test_root, 'results', run_name);
C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
F = dir(fullfile(d, 'FOM*_Q*.mat')); F = load(fullfile(d, F(1).name));
sfx = 'GA';
R.full = load(fullfile(d, sprintf('ROM_%s%s_Phi%03d_Q1000_K10.mat', method, sfx, phi)));
R.IR   = load(fullfile(d, sprintf('ROM_%sIRG%s_Phi%03d_CC%03d_Q1000_K10.mat', method, sfx, phi, n_cc)));
R.SC   = load(fullfile(d, sprintf('ROM_%sIRGSC%s_Phi%03d_CC%03d_Q1000_K10.mat', method, sfx, phi, n_cc)));
keep = F.t(:)' <= t_end + 1e-12;
tu = 1e6 * F.t(keep);
lab = struct('full', sprintf('%s, full interface', method), ...
             'IR', sprintf('IR, $n_\\mathrm{cc} = %d$', n_cc), ...
             'SC', sprintf('IR+SC, $n_\\mathrm{cc} = %d$', n_cc));

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 11]);
tl = tiledlayout(fig, numel(faces_h) + 1, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
axs = gobjects(numel(faces_h) + 1, 1); panel = 'abcd';
for i = 1:numel(faces_h)
    lbl = faces_h{i}; g = C.Interfaces.(lbl).gap_nodes(:);
    [~, n] = max(max(F.y_contact.(lbl).normal(:, keep) - g, [], 2));
    axs(i) = nexttile(tl); hold(axs(i), 'on');
    yline(axs(i), 1e6 * g(n), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0, 'DisplayName', 'wall');
    plot(axs(i), tu, 1e6 * F.y_contact.(lbl).normal(n, keep), '-', 'Color', col.FOM, ...
        'LineWidth', 1.6, 'DisplayName', 'FOM');
    for m = {'full', 'IR', 'SC'}
        plot(axs(i), tu, 1e6 * R.(m{1}).y_contact.(lbl).normal(n, keep), '--', 'Color', col.(m{1}), ...
            'LineWidth', 1.1, 'DisplayName', lab.(m{1}));
    end
    ylabel(axs(i), sprintf('$u_n^{\\mathrm{%s}}$ [$\\mu$m]', lbl), 'Interpreter', 'latex');
    title(axs(i), sprintf('(%s) bumpstop %s, $g = %.1f\\,\\mu$m', panel(i), lbl, 1e6 * g(n)), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    axs(i).TitleHorizontalAlignment = 'left';
    set(axs(i), 'XTickLabel', []);
end
axs(end) = nexttile(tl); hold(axs(end), 'on');
Yf = stack(F.y_contact, keep); nf = max(sqrt(sum(Yf.^2, 1)));
for m = {'full', 'IR', 'SC'}
    g = 100 * sqrt(sum((Yf - stack(R.(m{1}).y_contact, keep)).^2, 1)) / nf;
    plot(axs(end), tu, max(g, 1e-6), '-', 'Color', col.(m{1}), 'LineWidth', 1.1, 'HandleVisibility', 'off');
end
yline(axs(end), 1, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
set(axs(end), 'YScale', 'log', 'YTick', 10.^(-4:2:2)); ylim(axs(end), [1e-4 1e2]);
ylabel(axs(end), 'GRE$(t)$ [\%]', 'Interpreter', 'latex');
xlabel(axs(end), 'Time [$\mu$s]', 'Interpreter', 'latex');
title(axs(end), sprintf('(%s) error on all contact nodes', panel(numel(faces_h) + 1)), ...
    'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
axs(end).TitleHorizontalAlignment = 'left';
for k = 1:numel(axs)
    set(axs(k), 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
    if ~isempty(axs(k).Toolbar), axs(k).Toolbar.Visible = 'off'; end
end
linkaxes(axs, 'x'); xlim(axs(end), [0 tu(end)]);
lg = legend(axs(1), 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off');
lg.Layout.Tile = 'north';
exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [out '.png'], 'Resolution', 300);
fprintf('Saved %s.{pdf,png}\n', out);

function Y = stack(yc, keep)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).X(:, keep); yc.(f{1}).Y(:, keep)]; %#ok<AGROW>
    end
end
