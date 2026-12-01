%% =====================================================================
%  TRANSIENT FIGURE - Section "Two-Dimensional Structures"
%
%  V2 at 45 deg, RM at m*, 125 us window, the four faces (R, T, L, B) with
%  e(t) underneath (log scale). Two versions:
%    val_2d_transient_un        FOM, IR and IR-SC at the same n_L
%    val_2d_transient_un_full   the same plus the full-interface ROMs: MT and
%                               RM at the same m* (RM green, IR purple, IR-SC dark red,
%                               blue for MT as in the CMS figure)
%
%  Displacements are along x (R, L) and y (T, B), positive to the right / up, so
%  the gap of L and B is below zero. All displacement panels share one scale.
%
%  e(t) is the GRE(t) of test_04_postProcessing: norm of the error over all
%  contact nodes at each instant, normalised by the largest FOM norm of the
%  run, in percent.
%
%  Mesh names follow the thesis: V1 = DummyStructureAbaqus_V4, V2 = _V5.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
folder = 'Campaign2D_B15F_V5_dir045_m50';
method = 'Rubin'; phi = 50; n_L = 16;    % m* = 50 (test_04_rerunV2_45_m50)
faces  = {'R', 'T', 'L', 'B'};
t_end  = 125e-6;
out_dir = fullfile(test_root, 'figures');
fs = 8;
panel = 'abcdefg';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

% series: legend label, colour, line style, line width (drawn in the order of keys)
S.FOM = {'FOM',                          [0.10 0.10 0.10],     '-',  1.8};
S.MT  = {sprintf('MT, $m = %d$', phi),   [0.165 0.471 0.839],  '-',  1.2};
S.RM  = {sprintf('RM, $m = %d$', phi),   [0.106 0.686 0.478],  '-',  1.2};
S.IR  = {'RM-IR',                        [0.835 0.369 0.000],  '--', 1.5};
S.SC  = {'RM-IR-SC',                     [0.000 0.620 0.870],  '--', 1.5};
S_g = S;                            % palette of the version with the full ROMs: no repeated hues
S_g.IR = {'RM-IR',                       [0.58 0.24 0.69],     '--', 1.6};   % purple
S_g.SC = {'RM-IR-SC',                    [0.70 0.05 0.10],     '--', 1.6};   % dark red
versions = struct('name', {'val_2d_transient_un', 'val_2d_transient_un_full'}, ...
                  'keys', {{'FOM', 'IR', 'SC'}, {'FOM', 'MT', 'RM', 'IR', 'SC'}}, ...
                  'pal',  {S, S_g});

%% --- Data -------------------------------------------------------------
d = fullfile(test_root, 'results', 'THESIS', folder);
C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'), 't', 'y_contact');
Y.FOM = F.y_contact;
Y.IR = getfield(load(fullfile(d, sprintf('ROM_%sIRGGA_Phi%03d_CC%03d_Q1000_K10.mat', method, phi, n_L)), 'y_contact'), 'y_contact');
Y.SC = getfield(load(fullfile(d, sprintf('ROM_%sIRGSCGA_Phi%03d_CC%03d_Q1000_K10.mat', method, phi, n_L)), 'y_contact'), 'y_contact');
Y.RM = getfield(load(fullfile(d, sprintf('ROM_%sGA_Phi%03d_Q1000_K10.mat', method, phi)), 'y_contact'), 'y_contact');
Y.MT = getfield(load(fullfile(d, sprintf('ROM_MTGA_Phi%03d_Q1000_K10.mat', phi)), 'y_contact'), 'y_contact');
keep = F.t(:)' <= t_end + 1e-12; tu = 1e6 * F.t(keep);
Yf = stack_all(F.y_contact, keep);
nf = max(sqrt(sum(stack_all(F.y_contact, true(size(F.t(:)'))).^2, 1)));

%% --- Figures ----------------------------------------------------------
for v = versions
    pal = v.pal; keys = v.keys;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 14 15]);
    tl = tiledlayout(fig, numel(faces) + 1, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    axs = gobjects(numel(faces) + 1, 1);
    for i = 1:numel(faces)
        f = faces{i}; g = C.Interfaces.(f).gap_nodes(:);
        [~, n] = max(max(F.y_contact.(f).normal(:, keep) - g, [], 2));
        axs(i) = nexttile(tl); hold(axs(i), 'on');
        sg = ternary(ismember(f, {'L', 'B'}), -1, 1);   % normal points to the wall: -x on L, -y on B
        yline(axs(i), sg * 1e6 * g(n), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0, 'HandleVisibility', 'off');
        for k = keys
            p = pal.(k{1});
            plot(axs(i), tu, sg * 1e6 * Y.(k{1}).(f).normal(n, keep), p{3}, 'Color', p{2}, 'LineWidth', p{4}, ...
                'DisplayName', p{1});
        end
        ylabel(axs(i), sprintf('$u_%s^{\\mathrm{%s}}$ [$\\mu$m]', ternary(ismember(f, {'R', 'L'}), 'x', 'y'), f), 'Interpreter', 'latex');
        title(axs(i), sprintf('(%s) interface %s', panel(i), f), 'Interpreter', 'latex', ...
            'FontSize', fs, 'FontWeight', 'normal');
        axs(i).TitleHorizontalAlignment = 'left';
        set(axs(i), 'XTickLabel', []);
    end
    yl = cell2mat(arrayfun(@(a) ylim(a), axs(1:numel(faces)), 'UniformOutput', false));
    set(axs(1:numel(faces)), 'YLim', [min(yl(:, 1)) max(yl(:, 2))]);      % all displacement panels on the same scale
    axs(end) = nexttile(tl); hold(axs(end), 'on');
    for k = keys(2:end)
        p = pal.(k{1});
        e = 100 * sqrt(sum((Yf - stack_all(Y.(k{1}), keep)).^2, 1)) / nf;
        plot(axs(end), tu, max(e, 1e-6), '-', 'Color', p{2}, 'LineWidth', 1.2);
    end
    yline(axs(end), 1, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    set(axs(end), 'YScale', 'log', 'YTick', 10.^(-4:2:2), 'YMinorGrid', 'off', 'YMinorTick', 'off'); ylim(axs(end), [1e-4 1e2]);
    ylabel(axs(end), '$e(t)$ [\%]', 'Interpreter', 'latex');
    xlabel(axs(end), 'Time [$\mu$s]', 'Interpreter', 'latex');
    title(axs(end), sprintf('(%s) error on all contact nodes', panel(numel(faces) + 1)), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    axs(end).TitleHorizontalAlignment = 'left';
    for a = axs'
        set(a, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
            'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
        if ~isempty(a.Toolbar), a.Toolbar.Visible = 'off'; end
    end
    linkaxes(axs, 'x'); xlim(axs(end), [0 tu(end)]);
    lg = legend(axs(1), 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
        'Box', 'off', 'NumColumns', 3);
    lg.Layout.Tile = 'north';
    title(tl, sprintf('V2, $45^\\circ$, RM, $m^* = %d$, $n_L = %d$', phi, n_L), 'Interpreter', 'latex', 'FontSize', fs);
    base = fullfile(out_dir, v.name);
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [base '.png'], 'Resolution', 300);
    fprintf('  %s.{pdf,png}\n', base);
end

%% =====================================================================
function Y = stack_all(yc, keep)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).X(:, keep); yc.(f{1}).Y(:, keep)]; %#ok<AGROW>
    end
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
