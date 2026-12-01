%% =====================================================================
%  FOM TRANSIENTS FOR EVERY CONTACT STIFFNESS - 2D benchmark V5, 45 deg shock
%
%  As test_04_sensFomFigure (normal displacement u_n of the node of each face
%  that gets closest to its wall, wall dashed; the node is chosen per case),
%  but with the four values of k_mult overlaid. One figure per damping value;
%  one row per face (R, T, L, B), one column per shock amplitude.
%
%  Output: figures/sens_V5_fom_k_<beta tag>.{pdf,png}
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

ks    = [0.05, 0.5, 2, 10];
amps  = [1e5, 3e5];
atag  = {'A100', 'A300'};
tmax  = 45;                                         % us shown
faces = {'R', 'T', 'L', 'B'};
panel = 'abcdefgh';
kcol  = [0.55 0.78 0.93; 0.25 0.55 0.85; 0.15 0.30 0.65; 0.05 0.10 0.30];   % light = soft, dark = stiff
betas = struct('tag', {'b16', 'b150', 'b1000'}, ...
               'tex', {'1.6\cdot10^{-11}', '1.5\cdot10^{-10}', '10^{-9}'}, ...
               'Q',   {200, 21, 3.2});
fs = 8;

for ib = 1:numel(betas)
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 20 13.5]);
    tl  = tiledlayout(fig, numel(faces), numel(amps), 'TileSpacing', 'compact', 'Padding', 'compact');
    hl = gobjects(0); lleg = {};
    for k = 1:numel(faces)
        for ia = 1:numel(amps)
            ax = nexttile(tl, (k - 1) * numel(amps) + ia); hold(ax, 'on');
            g0 = nan(1, numel(ks));
            for ik = 1:numel(ks)
                d = fullfile(test_root, 'results', 'Sens2D_V5', ...
                    sprintf('k%g_%s_%s', ks(ik), betas(ib).tag, atag{ia}));
                f = dir(fullfile(d, 'FOMGA_*.mat'));
                F = load(fullfile(f(1).folder, f(1).name), 't', 'y_contact');
                C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
                keep = 1e6 * F.t(:)' <= tmax;
                g = C.Interfaces.(faces{k}).gap_nodes(:);
                u = F.y_contact.(faces{k}).normal(:, keep);
                [~, n] = max(max(u - g, [], 2));
                g0(ik) = 1e6 * g(n);
                h = plot(ax, 1e6 * F.t(keep), 1e6 * u(n, :), '-', 'Color', kcol(ik, :), 'LineWidth', 1.0);
                if k == 1 && ia == 1
                    hl(end+1) = h; %#ok<SAGROW>
                    lleg{end+1} = sprintf('$k_\\mathrm{mult}$ = %g', ks(ik)); %#ok<SAGROW>
                end
            end
            hw = yline(ax, g0(1), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0);
            uistack(hw, 'bottom');
            if k == 1 && ia == 1
                hl(end+1) = hw; lleg{end+1} = 'wall'; %#ok<SAGROW>
            end
            xlim(ax, [0 tmax]);
            mant = amps(ia) / 10^floor(log10(amps(ia)));
            if mant == 1, amp_tex = sprintf('10^{%d}', floor(log10(amps(ia))));
            else, amp_tex = sprintf('%g\\cdot10^{%d}', mant, floor(log10(amps(ia)))); end
            title(ax, sprintf('(%s) $%s$ g, interface %s, $g_0 = %.1f\\,\\mu$m', panel((k - 1) * numel(amps) + ia), ...
                amp_tex, faces{k}, g0(1)), 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
            ax.TitleHorizontalAlignment = 'left';
            if k == 1 && ia == 1, ax1 = ax; end
            if ia == 1, ylabel(ax, sprintf('$u_n^{\\mathrm{%s}}$ [$\\mu$m]', faces{k}), 'Interpreter', 'latex'); end
            if k == numel(faces), xlabel(ax, 'Time [$\mu$s]', 'Interpreter', 'latex'); end
            if k < numel(faces), set(ax, 'XTickLabel', []); end
            set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
                'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
            if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
        end
    end
    lg = legend(ax1, hl, lleg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
        'NumColumns', 3, 'Box', 'off');
    lg.Layout.Tile = 'north';
    title(tl, sprintf('FOM, $\\beta = %s$ s  ($Q \\approx %g$ at 50 MHz), $45^\\circ$', betas(ib).tex, betas(ib).Q), ...
        'Interpreter', 'latex', 'FontSize', fs + 1);

    out = fullfile(test_root, 'figures', ['sens_V5_fom_k_' betas(ib).tag]);
    exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [out '.png'], 'Resolution', 300);
    fprintf('Saved %s.{pdf,png}\n', out);
    close(fig);
end
