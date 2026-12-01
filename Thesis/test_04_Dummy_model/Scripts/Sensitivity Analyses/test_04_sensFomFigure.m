%% =====================================================================
%  FOM TRANSIENTS OF THE SENSITIVITY CAMPAIGN - 2D benchmark V5, 45 deg shock
%
%  What the windows of test_04_sensWindowFigures are made of, drawn as the 2D
%  validation transients (test_04_valFigures): normal displacement u_n of the
%  node of each face that gets closest to its wall, FOM in black, wall dashed
%  (u_n = g_0 is contact). FOM at k_mult 0.5 (the closest to the 3D) and
%  beta = 1.5e-10 s. One row per face (R, T, L, B), one column per shock
%  amplitude. The shaded bands are the windows of the first 2 impacts and of the
%  first 3 (4 at 3e5 g).
%
%  Output: figures/sens_V5_fom.{pdf,png}
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

cases = {'k0.5_b150_A100', 'k0.5_b150_A300'};
amps  = [1e5, 3e5];
nsec  = [3, 4];                                     % second window, in impacts (the 3rd and 4th at 3e5 g are one burst)
tmax  = 45;                                         % us shown
faces = {'R', 'T', 'L', 'B'};
panel = 'abcdefgh';
fs = 8;

S = readtable(fullfile(test_root, 'results', 'Sens2D_V5', 'summary.csv'), 'TextType', 'string');
S.Properties.VariableNames{1} = 'cname';

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 20 13]);
tl  = tiledlayout(fig, numel(faces), numel(cases), 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:numel(faces)
    for ic = 1:numel(cases)
        d = fullfile(test_root, 'results', 'Sens2D_V5', cases{ic});
        f = dir(fullfile(d, 'FOMGA_*.mat')); F = load(fullfile(f(1).folder, f(1).name), 't', 'y_contact');
        C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
        t = 1e6 * F.t(:)';
        r = S(S.cname == cases{ic} & S.model == "Rubin", :);
        nb = nsec(ic); Wb = r.(sprintf('W%d_us', nb));
        keep = t <= tmax;
        g = C.Interfaces.(faces{k}).gap_nodes(:);
        u = F.y_contact.(faces{k}).normal(:, keep);
        [~, n] = max(max(u - g, [], 2));                % node that gets closest to the wall
        y = 1e6 * u(n, :);

        ax = nexttile(tl, (k - 1) * numel(cases) + ic); hold(ax, 'on');
        hw = plot(ax, [0 tmax], 1e6 * g(n) * [1 1], '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0, 'DisplayName', 'wall');
        hf = plot(ax, t(keep), y, '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 1.1, 'DisplayName', 'FOM');
        xlim(ax, [0 tmax]); ylim(ax, 'auto');
        yl = ylim(ax); yl = yl + 0.06 * diff(yl) * [-1 1];     % the limits of the data, with a margin
        if k == 1, yl(2) = yl(2) + 0.2 * diff(yl); end         % room for the window labels
        ylim(ax, yl);
        pb = patch(ax, [0 Wb Wb 0], yl([1 1 2 2]), [0.5 0.5 0.5], 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        pa = patch(ax, [0 r.W2_us r.W2_us 0], yl([1 1 2 2]), [0.5 0.5 0.5], 'FaceAlpha', 0.18, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        uistack([pa pb], 'bottom');
        if k == 1
            text(ax, r.W2_us / 2, yl(2) - 0.03 * diff(yl), '2 impacts', 'Interpreter', 'latex', 'FontSize', fs - 1, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
            text(ax, r.W2_us + 0.4, yl(2) - 0.03 * diff(yl), sprintf('%d impacts', nb), 'Interpreter', 'latex', 'FontSize', fs - 1, ...
                'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
        end
        mant = amps(ic) / 10^floor(log10(amps(ic)));
        if mant == 1, amp_tex = sprintf('10^{%d}', floor(log10(amps(ic))));
        else, amp_tex = sprintf('%g\\cdot10^{%d}', mant, floor(log10(amps(ic)))); end
        title(ax, sprintf('(%s) $%s$ g, interface %s, $g_0 = %.1f\\,\\mu$m', panel((k - 1) * numel(cases) + ic), ...
            amp_tex, faces{k}, 1e6 * g(n)), 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        if ic == 1, ylabel(ax, sprintf('$u_n^{\\mathrm{%s}}$ [$\\mu$m]', faces{k}), 'Interpreter', 'latex'); end
        if k == numel(faces), xlabel(ax, 'Time [$\mu$s]', 'Interpreter', 'latex'); end
        if k < numel(faces), set(ax, 'XTickLabel', []); end
        set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
            'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
        if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
        if k == 1 && ic == 1, ax1 = ax; hl = [hf hw]; end
    end
end
lg = legend(ax1, hl, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off');
lg.Layout.Tile = 'north';
title(tl, '$k_\mathrm{mult} = 0.5$, $\beta = 1.5\cdot10^{-10}$ s, $45^\circ$', 'Interpreter', 'latex', 'FontSize', fs + 1);

out = fullfile(test_root, 'figures', 'sens_V5_fom');
exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [out '.png'], 'Resolution', 300);
fprintf('Saved %s.{pdf,png}\n', out);
