%% =====================================================================
%  SCHEME OF THE SENSITIVITY CAMPAIGN - 2D benchmark V5
%
%  Full factorial grid contact stiffness x damping x shock amplitude, every
%  case run with the FOM and the four reduced models.
%
%  Drawn directly at the text width (17 cm) so that it is included with
%  width = \textwidth and no scaling: text in the boxes 8 pt, detail lines
%  7 pt, column titles 9 pt. The Q values at 50 MHz go in the caption.
%
%  Output: figures/sens_V5_scheme.{pdf,png}
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

W = 17; H = 6.8;                                    % figure size [cm], axes in cm
fs = 8; fs_head = 9; fs_det = 7;
col = [0.165 0.471 0.839; 0.922 0.408 0.204; 0.384 0.314 0.839; 0.106 0.686 0.478];   % blue, orange, violet, green

heads = {'Contact stiffness', 'Damping, $C = \alpha M + \beta K$', 'Shock', 'Models'};
cols = {
  {'$k_\mathrm{mult} = 0.05$', '$k_\mathrm{mult} = 0.5$', '$k_\mathrm{mult} = 2$', '$k_\mathrm{mult} = 10$'}
  {'$\alpha = 31.4$ s$^{-1}$, $\beta = 1.6\cdot10^{-11}$ s', '$\alpha = 31.3$ s$^{-1}$, $\beta = 1.5\cdot10^{-10}$ s', ...
   '$\alpha = 30.4$ s$^{-1}$, $\beta = 10^{-9}$ s'}
  {'$10^{5}$ g', '$3\cdot10^{5}$ g'}
  {'FOM (6484 DOF)', 'MT ($m$ = 200)', 'RM ($m$ = 200)', ...
   'RM-IR ($m$ = 200, $n_L$ = 16)', 'RM-IR-SC ($m$ = 200, $n_L$ = 16)'}};
sub = {'', {'$Q = 1000$ at 5 kHz, $Q \approx 200$ at 50 MHz', '$Q = 1000$ at 5 kHz, $Q \approx 21$ at 50 MHz', '$Q = 1000$ at 5 kHz, $Q \approx 3.2$ at 50 MHz'}, {'half-sine 1 $\mu$s, 45$^\circ$', 'half-sine 1 $\mu$s, 45$^\circ$'}, ''};
bw = [2.4 4.9 2.0 4.4];                           % widths of the boxes [cm]
bh = [0.9 1.15 1.15 0.9];                           % heights of the boxes [cm]
gap = (W - 0.1 - sum(bw)) / 3;
xl = 0.05 + [0, cumsum(bw(1:3) + gap)];             % left edges
xc = xl + bw / 2;                                   % centres of the columns
ytop = 5.4;                                         % centre of the first model box

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 W H]);
ax = axes(fig, 'Units', 'normalized', 'Position', [0 0 1 1]); hold(ax, 'on');
axis(ax, 'off'); xlim(ax, [0 W]); ylim(ax, [0 H]);
% near-white anchors at the corners: exportgraphics would otherwise trim the margins
plot(ax, [0 W 0 W], [0 0 H H], '.', 'Color', [0.99 0.99 0.99], 'MarkerSize', 2);

yc = cell(1, 4);
yc{4} = linspace(ytop, 1.2, 5);
yc{1} = linspace(ytop, 1.2, 4);
yc{2} = mean(yc{1}) + [1 0 -1] * 1.5;
yc{3} = mean(yc{1}) + [1 -1] * 1.0;

% links between consecutive columns: every box with every box (full grid)
lc = [0.8 0.8 0.8];
for ic = 1:2
    for a = 1:numel(yc{ic})
        for b = 1:numel(yc{ic + 1})
            plot(ax, [xc(ic) + bw(ic) / 2, xc(ic + 1) - bw(ic + 1) / 2], [yc{ic}(a), yc{ic + 1}(b)], '-', ...
                'Color', lc, 'LineWidth', 0.6);
        end
    end
end
for a = 1:numel(yc{3})
    plot(ax, [xc(3) + bw(3) / 2, xc(4) - bw(4) / 2], [yc{3}(a), mean(yc{4})], '-', 'Color', lc, 'LineWidth', 0.6);
end

for ic = 1:4
    text(ax, xc(ic), H - 0.3, heads{ic}, 'Interpreter', 'latex', 'FontSize', fs_head, ...
        'HorizontalAlignment', 'center', 'Color', col(ic, :));
    for a = 1:numel(yc{ic})
        rectangle(ax, 'Position', [xc(ic) - bw(ic) / 2, yc{ic}(a) - bh(ic) / 2, bw(ic), bh(ic)], 'Curvature', 0.2, ...
            'FaceColor', [1 1 1], 'EdgeColor', col(ic, :), 'LineWidth', 1.0);
        s = sub{ic};
        if iscell(s), s = s{min(a, numel(s))}; end
        if isempty(s)
            text(ax, xc(ic), yc{ic}(a), cols{ic}{a}, 'Interpreter', 'latex', 'FontSize', fs, ...
                'HorizontalAlignment', 'center');
        else
            text(ax, xc(ic), yc{ic}(a) + 0.18, cols{ic}{a}, 'Interpreter', 'latex', 'FontSize', fs, ...
                'HorizontalAlignment', 'center');
            text(ax, xc(ic), yc{ic}(a) - 0.22, s, 'Interpreter', 'latex', 'FontSize', fs_det, ...
                'HorizontalAlignment', 'center', 'Color', [0.4 0.4 0.4]);
        end
    end
end
text(ax, mean(xc(1:3)), 0.4, '$4 \times 3 \times 2 = 24$ cases, 100 $\mu$s each', 'Interpreter', 'latex', ...
    'FontSize', fs, 'HorizontalAlignment', 'center');

out = fullfile(test_root, 'figures', 'sens_V5_scheme');
exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [out '.png'], 'Resolution', 300);
fprintf('Saved %s.{pdf,png}\n', out);
