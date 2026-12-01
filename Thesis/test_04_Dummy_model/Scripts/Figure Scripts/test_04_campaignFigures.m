%% =====================================================================
%  CAMPAIGN FIGURES - 2D benchmark, V4/V5 x 0/45 deg
%
%  Print versions of the campaign run by test_04_campaign, in the style of
%  test_04_meshFigure and test_04_thesisFigures. One 2x2 figure per result,
%  one panel per configuration, shared axes so the panels compare directly:
%
%    campaign_conv_phi_<metric>   MT, CB, Rubin (full interface) against phi
%    campaign_ir_ncc_<metric>     CB and Rubin at phi_ir against n_cc, with
%                                 (IRGSC, dashed) and without (IRG, solid)
%                                 the static correction; the dotted line is
%                                 the same model without interface reduction
%
%  Both are written for the two error metrics of test_04_postProcessing:
%    full  GRE over the whole 50 us
%    win   GRE over the first 25 %, before the trajectories diverge
%  Read from summary_full.csv of each folder: post-process them first.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
configs = { 'archive_2026-10-18/Campaign2D_V4_dir00_genalpha', 'V4, $0^\circ$'
            'archive_2026-10-18/Campaign2D_V4_dir45_genalpha', 'V4, $45^\circ$'
            'archive_2026-10-18/Campaign2D_V5_dir00_genalpha', 'V5, $0^\circ$'
            'archive_2026-10-18/Campaign2D_V5_dir45_genalpha', 'V5, $45^\circ$' };
metrics = { 'full', 'gre_full', [1e-6 1e2]
            'win',  'gre_win',  [1e-8 1e2] };
phi_ir  = 200;                     % phi of the interface reduction figure
out_dir = fullfile(test_root, 'figures');

% Same colours and markers as test_04_thesisFigures.
style.MT    = struct('color', [0.165 0.471 0.839], 'marker', '^', 'size', 4.5);
style.CB    = struct('color', [0.922 0.408 0.204], 'marker', 's', 'size', 6.5);   % larger: CB and Rubin often coincide, and CB is drawn first
style.Rubin = struct('color', [0.106 0.686 0.478], 'marker', 'o', 'size', 4.5);
fs = 8;

%% --- Data -------------------------------------------------------------
T = cell(size(configs, 1), 1);
for k = 1:size(configs, 1)
    T{k} = readtable(fullfile(test_root, 'results', configs{k, 1}, 'summary_full.csv'), ...
        'TextType', 'string');
end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
panel = 'abcd';

for im = 1:size(metrics, 1)
    col  = metrics{im, 2};
    ylims = metrics{im, 3};

    %% --- Convergence in phi ------------------------------------------
    fig = new_figure(16, 11.5);
    tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:size(configs, 1)
        ax = nexttile(tl); hold(ax, 'on');
        for m = ["MT", "CB", "Rubin"]
            s = style.(m);
            r = sortrows(T{k}(T{k}.method == m & T{k}.n_cc == 0, :), 'phi');
            plot(ax, r.phi, r.(col), '-', 'Color', s.color, 'LineWidth', 1.2, ...
                'Marker', s.marker, 'MarkerSize', s.size, 'MarkerFaceColor', s.color, ...
                'DisplayName', char(m));
        end
        set(ax, 'YScale', 'log', 'XTick', [100 200 300]);
        xlim(ax, [80 320]); ylim(ax, ylims);
        set(ax, 'YTick', 10.^(log10(ylims(1)):2:log10(ylims(2))));
        panel_labels(ax, k, panel, configs{k, 2}, fs);
        if k > 2, xlabel(ax, 'Retained modes $\phi$', 'Interpreter', 'latex'); end
        if mod(k, 2) == 1, ylabel(ax, gre_label(metrics{im, 1}), 'Interpreter', 'latex'); end
        style_axes(ax, fs);
        if k == 1
            lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, ...
                'Orientation', 'horizontal', 'Box', 'off');
            lg.Layout.Tile = 'north';
        end
    end
    export_figure(fig, fullfile(out_dir, ['campaign_conv_phi_' metrics{im, 1}]));

    %% --- Interface reduction against n_cc ----------------------------
    fig = new_figure(16, 11.5);
    tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:size(configs, 1)
        ax = nexttile(tl); hold(ax, 'on');
        n_bnd = max(T{k}.n_cc);
        for m = ["CB", "Rubin"]
            s = style.(m);
            % same model without interface reduction: the target
            base = T{k}(T{k}.method == m & T{k}.n_cc == 0 & T{k}.phi == phi_ir, :);
            yline(ax, base.(col), ':', 'Color', s.color, 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            r = sortrows(T{k}(T{k}.method == m + "IRG" & T{k}.phi == phi_ir, :), 'n_cc');
            plot(ax, r.n_cc, r.(col), '-', 'Color', s.color, 'LineWidth', 1.2, ...
                'Marker', s.marker, 'MarkerSize', s.size, 'MarkerFaceColor', s.color, ...
                'DisplayName', sprintf('%s IR', m));
            r = sortrows(T{k}(T{k}.method == m + "IRGSC" & T{k}.phi == phi_ir, :), 'n_cc');
            plot(ax, r.n_cc, r.(col), '--', 'Color', s.color, 'LineWidth', 1.2, ...
                'Marker', s.marker, 'MarkerSize', s.size, 'MarkerFaceColor', 'w', ...
                'DisplayName', sprintf('%s IR+SC', m));
        end
        cc = unique(T{k}.n_cc(T{k}.n_cc > 0));
        set(ax, 'XScale', 'log', 'YScale', 'log', 'XTick', cc, 'XMinorTick', 'off', ...
            'XMinorGrid', 'off');
        xlim(ax, [cc(1) / 1.25, n_bnd * 1.25]); ylim(ax, ylims);
        set(ax, 'YTick', 10.^(log10(ylims(1)):2:log10(ylims(2))));
        panel_labels(ax, k, panel, sprintf('%s, $n_\\mathrm{bnd} = %d$', configs{k, 2}, n_bnd), fs);
        if k > 2, xlabel(ax, 'Interface modes $n_\mathrm{cc}$', 'Interpreter', 'latex'); end
        if mod(k, 2) == 1, ylabel(ax, gre_label(metrics{im, 1}), 'Interpreter', 'latex'); end
        style_axes(ax, fs);
        if k == 1
            % the dotted target line gets a legend entry of its own
            plot(ax, NaN, NaN, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0, ...
                'DisplayName', 'no IR');
            lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, ...
                'Orientation', 'horizontal', 'Box', 'off', 'NumColumns', 5);
            lg.Layout.Tile = 'north';
        end
    end
    export_figure(fig, fullfile(out_dir, sprintf('campaign_ir_ncc_phi%03d_%s', phi_ir, metrics{im, 1})));
end
fprintf('Figures written to %s\n', out_dir);

%% =====================================================================
function fig = new_figure(w_cm, h_cm)
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 w_cm h_cm]);
end

function s = gre_label(metric)
    if strcmp(metric, 'win')
        s = 'GRE, first 25\% [\%]';
    else
        s = 'GRE [\%]';
    end
end

function panel_labels(ax, k, panel, name, fs)
    title(ax, sprintf('(%s) %s', panel(k), name), 'Interpreter', 'latex', ...
        'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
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
