%% =====================================================================
%  PREDICTABILITY FIGURE - sensitivity of the 2D impact problem (slides)
%
%  V4, shock at 0 deg, 300 us, Rubin phi = 300 without interface reduction
%  (within the step error of the FOM). For each beta, the same model is run
%  twice: nominal shock, and shock amplitude x (1 + 1e-9). The two copies
%  separate after a few impacts: the time at which they do is the horizon
%  beyond which no model, reduced or not, can follow the FOM point by point.
%
%  Rows 1-3: displacement towards the wall of the node of bumpstop T that
%  penetrates most, nominal (black) and perturbed (colour), wall at 5 um.
%  Row 4:    GRE(t) between the two copies, for the three dampings.
%
%  Output: figures/predictability_V4_dir000.{pdf,png} (16:9, slide size)
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);
R = fullfile(test_root, 'results');

% beta | nominal run | perturbed run | Rayleigh anchors, as given to the runs
cases = { 1.6e-11, fullfile(R, 'archive_2026-10-19_beta1.6e-11_300us', 'Campaign2D_LB300_V4_dir000'), ...
                   fullfile(R, 'stepstudy', 'V4_dir000_perturbed_1e-9'), ...
                   '$Q = 1000$ at 5 kHz, $Q = 10$ at 1 GHz'
          1.5e-10, fullfile(R, 'predictability', 'V4_dir000_beta1.5e-10'), ...
                   fullfile(R, 'predictability', 'V4_dir000_beta1.5e-10_pert'), ...
                   '$Q = 1000$ at 5 kHz, $Q = 10.6$ at 100 MHz'
          1.0e-09, fullfile(R, 'predictability', 'V4_dir000_beta1.0e-09'), ...
                   fullfile(R, 'predictability', 'V4_dir000_beta1.0e-09_pert'), ...
                   '$Q = 1000$ at 5 kHz, $Q = 1.6$ at 100 MHz' };
col   = [0.165 0.471 0.839; 0.922 0.408 0.204; 0.106 0.686 0.478];   % slots 1-3
gap_T = 5.0;                   % T wall [um]
fs    = 11;
out   = fullfile(test_root, 'figures', 'predictability_V4_dir000');

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 25 15.5]);
tl  = tiledlayout(fig, 5, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax  = gobjects(4, 1);
G   = cell(3, 1);
for k = 1:3
    A = ld(cases{k, 2}); P = ld(cases{k, 3});
    t = 1e6 * A.t(:)';
    [~, n] = max(max(A.y_contact.T.normal, [], 2));
    yA = 1e6 * A.y_contact.T.normal(n, :);
    yP = 1e6 * P.y_contact.T.normal(n, :);
    YA = stack(A.y_contact); YP = stack(P.y_contact);
    G{k} = 100 * sqrt(sum((YA - YP).^2, 1)) / max(sqrt(sum(YA.^2, 1)));

    ax(k) = nexttile(tl); hold(ax(k), 'on');
    yline(ax(k), gap_T, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2, 'HandleVisibility', 'off');
    plot(ax(k), t, yA, '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 1.4, 'DisplayName', 'nominal shock');
    plot(ax(k), t, yP, '--', 'Color', col(k, :), 'LineWidth', 1.4, ...
        'DisplayName', 'shock $\times(1+10^{-9})$');
    ylim(ax(k), [-1.5 5.8]);
    ylabel(ax(k), '$u_n^\mathrm{T}$ [$\mu$m]', 'Interpreter', 'latex');
    title(ax(k), sprintf('$\\beta = %s$ s \\quad (%s)', tex_sci(cases{k, 1}), cases{k, 4}), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    ax(k).TitleHorizontalAlignment = 'left';
    set(ax(k), 'XTickLabel', []);
    if k == 1
        lg = legend(ax(k), 'Interpreter', 'latex', 'FontSize', fs, ...
            'Orientation', 'horizontal', 'Box', 'off');
        lg.Layout.Tile = 'north';
    end
end

ax(4) = nexttile(tl, [2 1]); hold(ax(4), 'on');
for k = 1:3
    plot(ax(4), t, max(G{k}, 1e-12), '-', 'Color', col(k, :), 'LineWidth', 1.4, ...
        'DisplayName', sprintf('$\\beta = %s$ s', tex_sci(cases{k, 1})));
end
yline(ax(4), 1, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0, 'HandleVisibility', 'off');
set(ax(4), 'YScale', 'log', 'YTick', 10.^(-8:2:2));
ylim(ax(4), [1e-8 1e2]);
ylabel(ax(4), 'GRE$(t)$ [\%]', 'Interpreter', 'latex');
xlabel(ax(4), 'Time [$\mu$s]', 'Interpreter', 'latex');
legend(ax(4), 'Interpreter', 'latex', 'FontSize', fs, 'Location', 'southeast', ...
    'Orientation', 'horizontal', 'Box', 'off');

linkaxes(ax, 'x'); xlim(ax(4), [0 300]);
for k = 1:4
    set(ax(k), 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
    if ~isempty(ax(k).Toolbar), ax(k).Toolbar.Visible = 'off'; end
end
exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [out '.png'], 'Resolution', 300);
fprintf('Saved %s.{pdf,png}\n', out);

function S = ld(d)
    f = dir(fullfile(d, 'ROM_RubinGA_Phi300_*.mat'));
    S = load(fullfile(f(1).folder, f(1).name), 't', 'y_contact');
end
function s = tex_sci(x)
    e = floor(log10(x)); m = x / 10^e;
    if abs(m - 1) < 1e-9, s = sprintf('10^{%d}', e);
    else, s = sprintf('%.1f\\cdot 10^{%d}', m, e); end
end
function Y = stack(yc)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).X; yc.(f{1}).Y]; %#ok<AGROW>
    end
end
