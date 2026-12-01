%% =====================================================================
%  TRANSIENT FIGURE, BOTH SIMS - 3D accelerometer, coarse mesh, h = 0.25 ns
%
%  camp3D_transient_both   camp3D_transient_sim1 and _sim2 on one page,
%                          D (Sim 1) on the left, U (Sim 2) on the right:
%                            rows 1-4  four of the eight bumpstops (both
%                                      faces of stops A and C; B behaves as
%                                      A and D as C): displacement along z (up
%                                      positive) of the node that penetrates most over the
%                                      run, gap as a dashed grey line
%                            row 5     e(t) on all contact nodes
%
%  Same series, data and e(t) as test_05_transientFigure: RM at m*, IR and
%  IR-SC at the same n_cc, MT and RM at the same m. Displacements and gaps
%  are in um (mesh units).
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
cases = struct( ...
    'folder', {'Campaign3D_Sim1_h025', 'Campaign3D_Sim2_h025'}, ...
    'name',   {'D', 'U'}, ...
    'phi',    {1000, 200}, ...
    'n_cc',   {64, 64});
t_end = 15e-6;
faces = {'A', 'top'; 'A', 'bot'; 'C', 'top'; 'C', 'bot'};
fom_name = 'FOMGA_Q5_K0.003125.mat';
out_dir = fullfile(test_root, 'figures');
out_name = 'camp3D_transient_both';
fs = 8;
% series: legend label, colour, line style, line width (drawn in the order of keys)
P.FOM = {'FOM',                [0.10 0.10 0.10],     '-',  1.5};
P.MT  = {'MT, $m = m^*$',      [0.165 0.471 0.839],  '-',  1.0};
P.RM  = {'RM, $m = m^*$',      [0.106 0.686 0.478],  '-',  1.0};
P.IR  = {sprintf('RM-IR, $n_L = %d$', cases(1).n_cc),    [0.58 0.24 0.69],     '--', 1.3};
P.SC  = {sprintf('RM-IR-SC, $n_L = %d$', cases(1).n_cc), [0.70 0.05 0.10],     '--', 1.3};
keys = {'FOM', 'MT', 'RM', 'IR', 'SC'};
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% --- Figure -----------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 21]);
tl = tiledlayout(fig, size(faces, 1) + 1, numel(cases), 'TileSpacing', 'compact', 'Padding', 'compact');
axs = gobjects(0); axd = gobjects(0);
for c = 1:numel(cases)
    cs = cases(c); phi = cs.phi; n_cc = cs.n_cc;
    d = fullfile(test_root, 'results', 'THESIS', cs.folder);
    C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
    F = load(fullfile(d, fom_name), 't', 'y_contact');
    Y = struct('FOM', F.y_contact);
    Y.MT = get_yc(fullfile(d, sprintf('ROM_MTGA_Phi%03d_Q5_K0.003125.mat', phi)));
    Y.RM = get_yc(fullfile(d, sprintf('ROM_RubinGA_Phi%03d_Q5_K0.003125.mat', phi)));
    Y.IR = get_yc(fullfile(d, sprintf('ROM_RubinIRGGA_Phi%03d_CC%03d_Q5_K0.003125.mat', phi, n_cc)));
    Y.SC = get_yc(fullfile(d, sprintf('ROM_RubinIRGSCGA_Phi%03d_CC%03d_Q5_K0.003125.mat', phi, n_cc)));
    keep = F.t(:)' <= t_end + 1e-12; tu = 1e6 * F.t(keep);
    Yf = stack_normal(F.y_contact, keep);
    nf = max(sqrt(sum(stack_normal(F.y_contact, true(size(F.t(:)'))).^2, 1)));

    for i = 1:size(faces, 1)
        f = sprintf('stop_%s_%s', faces{i, :});
        g = C.Interfaces.(f).gap_nodes(:);
        [~, n] = max(max(F.y_contact.(f).normal(:, keep) - g, [], 2));
        tile = (i - 1) * numel(cases) + c;
        ax = nexttile(tl, tile); hold(ax, 'on'); axs(end+1) = ax; axd(end+1) = ax; %#ok<SAGROW>
        sg = ternary(strcmp(faces{i, 2}, 'bot'), -1, 1);   % normal points to the stopper: down on the lower face
        yline(ax, sg * g(n), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0, 'HandleVisibility', 'off');
        lim = sg * [g(n) g(n)];
        for k = keys
            p = P.(k{1});
            u = sg * Y.(k{1}).(f).normal(n, keep);
            plot(ax, tu, u, p{3}, 'Color', p{2}, 'LineWidth', p{4}, ...
                'DisplayName', p{1}, 'HandleVisibility', ternary(tile == 1, 'on', 'off'));
            lim = [min(lim(1), min(u)) max(lim(2), max(u))];
        end
        ylim(ax, lim + [-1 1] * 0.06 * diff(lim));
        if c == 1, ylabel(ax, '$u_z$ [$\mu$m]', 'Interpreter', 'latex'); end
        title(ax, sprintf('(%c) %s, stop %s, %s', 'a' + tile - 1, cs.name, faces{i, :}), ...
            'Interpreter', 'latex', 'FontSize', fs - 1, 'FontWeight', 'normal');
        set_time(ax, 1);
        if tile == 1, ax_leg = ax; end
    end

    tile = size(faces, 1) * numel(cases) + c;
    ax = nexttile(tl, tile); hold(ax, 'on'); axs(end+1) = ax; %#ok<SAGROW>
    for k = keys(2:end)
        p = P.(k{1});
        e = 100 * sqrt(sum((Yf - stack_normal(Y.(k{1}), keep)).^2, 1)) / nf;
        plot(ax, tu, max(e, 1e-6), '-', 'Color', p{2}, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    end
    yline(ax, 1, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    set(ax, 'YScale', 'log', 'YTick', 10.^(-4:2:2), 'YMinorGrid', 'off', 'YMinorTick', 'off');
    ylim(ax, [1e-4 1e2]);
    if c == 1, ylabel(ax, '$e(t)$ [\%]', 'Interpreter', 'latex'); end
    xlabel(ax, 'Time [$\mu$s]', 'Interpreter', 'latex');
    title(ax, sprintf('(%c) %s, error on all contact nodes', 'a' + tile - 1, cs.name), ...
        'Interpreter', 'latex', 'FontSize', fs - 1, 'FontWeight', 'normal');
    set_time(ax, 1);
    fprintf('  %s: RM m* = %d, n_cc = %d\n', cs.folder, phi, n_cc);
end
yl = cell2mat(arrayfun(@(a) ylim(a), axd(:), 'UniformOutput', false));
set(axd, 'YLim', [min(yl(:, 1)) max(yl(:, 2))]);      % all displacement panels on the same scale
for a = axs
    a.TitleHorizontalAlignment = 'left';
    set(a, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
    a.Title.FontSize = fs - 1;
    if ~isempty(a.Toolbar), a.Toolbar.Visible = 'off'; end
end
lg = legend(ax_leg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
    'Box', 'off', 'NumColumns', 5);
lg.Layout.Tile = 'north';
exportgraphics(fig, fullfile(out_dir, [out_name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, [out_name '.png']), 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', fullfile(out_dir, out_name));

%% =====================================================================
function set_time(ax, every)
% Grid line every us, tick label every `every` us, axis over 0-15 us.
    x = 0:15;
    lbl = arrayfun(@num2str, x, 'UniformOutput', false);
    lbl(mod(x, every) ~= 0) = {''};
    set(ax, 'XTick', x, 'XTickLabel', lbl, 'XTickLabelRotation', 0);
    xlim(ax, [0 15]);
end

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
