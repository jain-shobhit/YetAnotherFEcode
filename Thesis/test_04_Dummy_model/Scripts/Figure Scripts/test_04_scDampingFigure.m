%% =====================================================================
%  SC DAMPING FIGURE - why the static correction degrades corner impacts
%
%  V5, shock at 45 deg, Rubin phi = 200, interface reduced to n_cc = 32
%  (global), first 12 us. Two dampings side by side:
%    left   Rayleigh on the first two modes, Q = 1000 (the campaign): the
%           truncated CC modes, 0.17-1.8 GHz, are overdamped (zeta 6-68)
%    right  Q = 1000 at f1 and Q = 5 at 1.85 GHz: beta ~1.7e-11 s as in the
%           3D model, the truncated CC modes stay underdamped (zeta < 0.1)
%  Top: GRE(t) on all contact nodes. Bottom: error of the mean x position of
%  face R; after an impact its slope is the error on the rebound velocity.
%  FOM impacts are marked by the shaded bands.
%
%  Output: figures/sc_damping_V5_dir45.{pdf,png}
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

sets = { 'archive_2026-10-18/Campaign2D_V5_dir45_genalpha',  '(a) campaign damping: truncated CC overdamped'
         'SCtest_V5_dir45_lowbeta_12us',  '(b) low $\beta$ (3D-like): truncated CC underdamped' };
phi = 200; ncc = 32; t_end = 12e-6;
out = fullfile(test_root, 'figures', 'sc_damping_V5_dir45');

col.Rubin = [0.106 0.686 0.478];
col.IRG   = [0.922 0.408 0.204];
col.IRGSC = [0.165 0.471 0.839];
fs = 8;

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 10]);
tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax  = gobjects(2, 2);

for s = 1:2
    d = fullfile(test_root, 'results', sets{s, 1});
    F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'));
    R.Rubin = load(fullfile(d, sprintf('ROM_RubinGA_Phi%03d_Q1000_K10.mat', phi)));
    R.IRG   = load(fullfile(d, sprintf('ROM_RubinIRGGA_Phi%03d_CC%03d_Q1000_K10.mat', phi, ncc)));
    R.IRGSC = load(fullfile(d, sprintf('ROM_RubinIRGSCGA_Phi%03d_CC%03d_Q1000_K10.mat', phi, ncc)));
    keep = F.t(:)' <= t_end + 1e-12;
    tu = 1e6 * F.t(keep);

    % FOM impacts, any face
    a = false(size(tu));
    for f = fieldnames(F.y_contact)'
        a = a | any(F.y_contact.(f{1}).force(:, keep) > 0, 1);
    end
    on = find(diff([0 a]) == 1); off = find(diff([a 0]) == -1);

    Yf = stack(F.y_contact, keep); nf = max(sqrt(sum(Yf.^2, 1)));
    xf = mean(F.y_contact.R.X(:, keep), 1);

    ax(1, s) = nexttile(tl, s); hold(ax(1, s), 'on');
    ax(2, s) = nexttile(tl, s + 2); hold(ax(2, s), 'on');
    for k = 1:2
        for e = 1:numel(on)
            xr = [tu(max(on(e) - 1, 1)) tu(off(e))];
            patch(ax(k, s), [xr fliplr(xr)], [1e-12 1e-12 1e12 1e12] .* [1 1 1 1] .* (k == 1) + ...
                [-1e6 -1e6 1e6 1e6] .* (k == 2), [0.85 0.85 0.85], ...
                'EdgeColor', 'none', 'FaceAlpha', 0.6, 'HandleVisibility', 'off', ...
                'YLimInclude', 'off');
        end
    end
    lab = struct('Rubin', 'Rubin, no IR', 'IRG', 'IR, $n_\mathrm{cc} = 32$', ...
                 'IRGSC', 'IR+SC, $n_\mathrm{cc} = 32$');
    for m = {'Rubin', 'IRG', 'IRGSC'}
        Yr = stack(R.(m{1}).y_contact, keep);
        g  = 100 * sqrt(sum((Yf - Yr).^2, 1)) / nf;
        plot(ax(1, s), tu, max(g, 1e-12), '-', 'Color', col.(m{1}), 'LineWidth', 1.1, ...
            'DisplayName', lab.(m{1}));
        xr = mean(R.(m{1}).y_contact.R.X(:, keep), 1);
        plot(ax(2, s), tu, 1e9 * (xr - xf), '-', 'Color', col.(m{1}), 'LineWidth', 1.1, ...
            'HandleVisibility', 'off');
    end
    set(ax(1, s), 'YScale', 'log', 'YTick', 10.^(-6:2:0), 'XTickLabel', []);
    ylim(ax(1, s), [1e-6 1]);
    title(ax(1, s), sets{s, 2}, 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    ax(1, s).TitleHorizontalAlignment = 'left';
    xlabel(ax(2, s), 'Time [$\mu$s]', 'Interpreter', 'latex');
    if s == 1
        ylabel(ax(1, s), 'GRE$(t)$ [\%]', 'Interpreter', 'latex');
        ylabel(ax(2, s), '$\bar u_x^\mathrm{R} - \bar u_x^\mathrm{R,FOM}$ [nm]', 'Interpreter', 'latex');
    end
end
linkaxes(ax(:), 'x'); xlim(ax(1, 1), [0 1e6 * t_end]);
linkaxes(ax(2, :), 'y');
yl = max(abs(ylim(ax(2, 1)))); ylim(ax(2, 1), [-yl yl]);
for k = 1:numel(ax)
    set(ax(k), 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
    if ~isempty(ax(k).Toolbar), ax(k).Toolbar.Visible = 'off'; end
end
patch(ax(1, 1), NaN, NaN, [0.85 0.85 0.85], 'EdgeColor', 'none', 'DisplayName', 'FOM impact');
lg = legend(ax(1, 1), 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off');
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
