%% =====================================================================
%  TRANSIENT FIGURE - 3D accelerometer, coarse mesh, h = 0.25 ns
%
%  camp3D_transient_<sim>   RM at m*, IR and IR-SC at the same n_cc, with MT
%                           and RM at the same m (same style as the 2D
%                           val_2d_transient_un_full, test_04_transientFigure):
%                             rows 1-4  the eight bumpstops, one row per stop
%                                       (A-D), top face on the left, bottom
%                                       face on the right: displacement
%                                       along z (up positive) of the node that
%                                       penetrates most over the window, gap
%                                       as a dashed grey line
%                             row 5     e(t) on all contact nodes
%
%  Both sims over the whole run (0-15 us). Sim2 (3*10^5 g along +z) is
%  predictable throughout; in Sim1 (10^6 g along -z) every perturbation grows
%  to O(1) beyond ~5-7 us.
%
%  e(t): norm of the error on the normal displacement of every contact node
%  at each instant, normalised by the largest FOM norm of the run, in percent
%  (as in test_05_campaignFigures). Displacements and gaps are in um (mesh
%  units).
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
cases = struct( ...
    'folder', {'Campaign3D_Sim2_h025', 'Campaign3D_Sim1_h025'}, ...
    'tag',    {'sim2', 'sim1'}, ...
    'name',   {'U, $3\cdot10^5$ g', 'D, $10^6$ g'}, ...
    'phi',    {200, 1000}, ...
    'n_cc',   {64, 64}, ...
    't_end',  {15e-6, 15e-6});
stops = {'A', 'B', 'C', 'D'};
sides = {'top', 'bot'};
fom_name = 'FOMGA_Q5_K0.003125.mat';
out_dir = fullfile(test_root, 'figures');
fs = 8;
panel = 'abcdefghi';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

for c = 1:numel(cases)
    cs = cases(c); phi = cs.phi; n_cc = cs.n_cc;
    % series: legend label, colour, line style, line width (drawn in the order of keys)
    P.FOM = {'FOM',                          [0.10 0.10 0.10],     '-',  1.8};
    P.MT  = {sprintf('MT, $m = %d$', phi),   [0.165 0.471 0.839],  '-',  1.2};
    P.RM  = {sprintf('RM, $m = %d$', phi),   [0.106 0.686 0.478],  '-',  1.2};
    P.IR  = {'RM-IR',                        [0.58 0.24 0.69],     '--', 1.6};
    P.SC  = {'RM-IR-SC',                     [0.70 0.05 0.10],     '--', 1.6};
    keys = {'FOM', 'MT', 'RM', 'IR', 'SC'};

    %% --- Data ---------------------------------------------------------
    d = fullfile(test_root, 'results', 'THESIS', cs.folder);
    C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
    F = load(fullfile(d, fom_name), 't', 'y_contact');
    Y.FOM = F.y_contact;
    Y.MT = get_yc(fullfile(d, sprintf('ROM_MTGA_Phi%03d_Q5_K0.003125.mat', phi)));
    Y.RM = get_yc(fullfile(d, sprintf('ROM_RubinGA_Phi%03d_Q5_K0.003125.mat', phi)));
    Y.IR = get_yc(fullfile(d, sprintf('ROM_RubinIRGGA_Phi%03d_CC%03d_Q5_K0.003125.mat', phi, n_cc)));
    Y.SC = get_yc(fullfile(d, sprintf('ROM_RubinIRGSCGA_Phi%03d_CC%03d_Q5_K0.003125.mat', phi, n_cc)));
    keep = F.t(:)' <= cs.t_end + 1e-12; tu = 1e6 * F.t(keep);
    Yf = stack_normal(F.y_contact, keep);
    nf = max(sqrt(sum(stack_normal(F.y_contact, true(size(F.t(:)'))).^2, 1)));

    %% --- Figure -------------------------------------------------------
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 17]);
    tl = tiledlayout(fig, numel(stops) + 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    axs = gobjects(0); axd = gobjects(0);
    for i = 1:numel(stops)
        for j = 1:numel(sides)
            f = sprintf('stop_%s_%s', stops{i}, sides{j});
            g = C.Interfaces.(f).gap_nodes(:);
            [~, n] = max(max(F.y_contact.(f).normal(:, keep) - g, [], 2));
            ax = nexttile(tl); hold(ax, 'on'); axs(end+1) = ax; axd(end+1) = ax; %#ok<SAGROW>
            sg = ternary(strcmp(sides{j}, 'bot'), -1, 1);   % normal points to the stopper: down on the lower face
            yline(ax, sg * g(n), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0, 'HandleVisibility', 'off');
            lim = sg * [g(n) g(n)];
            for k = keys
                p = P.(k{1});
                u = sg * Y.(k{1}).(f).normal(n, keep);
                plot(ax, tu, u, p{3}, 'Color', p{2}, 'LineWidth', p{4}, ...
                    'DisplayName', p{1}, 'HandleVisibility', ternary(numel(axs) == 1, 'on', 'off'));
                lim = [min(lim(1), min(u)) max(lim(2), max(u))];
            end
            ylim(ax, lim + [-1 1] * 0.06 * diff(lim));
            if j == 1, ylabel(ax, '$u_z$ [$\mu$m]', 'Interpreter', 'latex'); end
            title(ax, sprintf('(%s) stop %s, %s', panel(numel(axs)), stops{i}, sides{j}), ...
                'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        end
    end
    yl = cell2mat(arrayfun(@(a) ylim(a), axd(:), 'UniformOutput', false));
    set(axd, 'YLim', [min(yl(:, 1)) max(yl(:, 2))]);      % all displacement panels on the same scale
    ax = nexttile(tl, [1 2]); hold(ax, 'on'); axs(end+1) = ax;
    for k = keys(2:end)
        p = P.(k{1});
        e = 100 * sqrt(sum((Yf - stack_normal(Y.(k{1}), keep)).^2, 1)) / nf;
        plot(ax, tu, max(e, 1e-6), '-', 'Color', p{2}, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    end
    yline(ax, 1, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    set(ax, 'YScale', 'log', 'YTick', 10.^(-4:2:2), 'YMinorGrid', 'off', 'YMinorTick', 'off');
    ylim(ax, [1e-4 1e2]);
    ylabel(ax, '$e(t)$ [\%]', 'Interpreter', 'latex');
    xlabel(ax, 'Time [$\mu$s]', 'Interpreter', 'latex');
    title(ax, sprintf('(%s) error on all contact nodes', panel(numel(axs))), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    for a = axs
        a.TitleHorizontalAlignment = 'left';
        set(a, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
            'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'XTick', 0:1:1e6 * cs.t_end);
        if ~isempty(a.Toolbar), a.Toolbar.Visible = 'off'; end
    end
    linkaxes(axs, 'x'); xlim(axs(end), [0 1e6 * cs.t_end]);
    lg = legend(axs(1), 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
        'Box', 'off', 'NumColumns', 5);
    lg.Layout.Tile = 'north';
    title(tl, sprintf('%s, RM, $m^* = %d$, $n_L = %d$', cs.name, phi, n_cc), ...
        'Interpreter', 'latex', 'FontSize', fs);
    base = fullfile(out_dir, ['camp3D_transient_' cs.tag]);
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [base '.png'], 'Resolution', 300);
    fprintf('  %s.{pdf,png}\n', base);
end

%% =====================================================================
function yc = get_yc(file)
    L = load(file, 'y_contact');
    yc = L.y_contact;
end

function Y = stack_normal(yc, keep)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).normal(:, keep)]; %#ok<AGROW>
    end
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
