%% =====================================================================
%  CMS FIGURE - Section "Two-Dimensional Structures" of the thesis
%
%  val_2d_cms_2row   one column per configuration, MT / CB / RM against m:
%                      top     tracking time within 1 % (full bars) and
%                              10 % (light bars behind them)
%                      bottom  GRE on two windows T_w (lines), a short one
%                              (dashed, open markers) and a long one (solid)
%
%  The two windows of each configuration are chosen so that they contain a
%  different number of FOM impacts (counted with contact_impacts) and stay
%  inside the predictability horizon, where the GRE still measures the
%  reduction error: V2 at 0 deg diverges after ~24 us, so its windows are
%  short. GRE as in test_04_postProcessing: contact DOFs along each face's
%  direction, Frobenius norm over the window.
%
%  Mesh names follow the thesis: V1 = DummyStructureAbaqus_V4, V2 = _V5.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
cfgs = struct( ...
    'folder', {'Campaign2D_B15F_V4_dir000', 'Campaign2D_B15F_V4_dir045', ...
               'Campaign2D_B15F_V5_dir000_h0125', 'Campaign2D_B15F_V5_dir045_m50'}, ...
    'name',   {'V1, $0^\circ$', 'V1, $45^\circ$', 'V2, $0^\circ$', 'V2, $45^\circ$'}, ...
    'T_w',    {[25 75] * 1e-6, [25 75] * 1e-6, [10 30] * 1e-6, [50 100] * 1e-6});
% V2 at 0 deg: ROMs at h = 0.125 ns against the FOM at 0.25 ns. At 0.25 ns
% the FOM is converged (0.015 % against 0.125 ns over 30 us) but the ROMs are
% not: on the flat impact of the whole face R their error drops by 3-7 times
% at 0.125 ns (test_04_rerunV2_00_h0125). The other configurations are the
% B15F campaign at 0.25 ns.
out_name = 'val_2d_cms_2row_h0125';
m_list  = [50 100 200 300];
methods = {'MT', 'CB', 'Rubin'};
lbl = struct('MT', 'MT', 'CB', 'CB', 'Rubin', 'RM');
col = struct('MT', [0.165 0.471 0.839], 'CB', [0.922 0.408 0.204], 'Rubin', [0.106 0.686 0.478]);
mk  = struct('MT', '^', 'CB', 's', 'Rubin', 'o');
gap_merge = 100e-9;                 % micro-contacts of one impact
out_dir = fullfile(test_root, 'figures');
fs = 8;
panel = 'abcd';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% --- Data -------------------------------------------------------------
ax_dir = {'X', 'Y'};
D = struct();
for k = 1:numel(cfgs)
    d = fullfile(test_root, 'results', 'THESIS', cfgs(k).folder);
    D(k).T = readtable(fullfile(d, 'tracking_time.csv'), 'TextType', 'string');
    C = load(fullfile(d, 'run_config.mat'), 'Interfaces', 'active_labels');
    F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'), 't', 'y_contact', 'contact_force');
    ev = contact_impacts(F.contact_force, gap_merge);
    D(k).n_imp = arrayfun(@(tw) nnz([ev.t_start] < tw), cfgs(k).T_w);
    D(k).gre = nan(numel(cfgs(k).T_w), numel(m_list), numel(methods));
    for j = 1:numel(methods)
        for i = 1:numel(m_list)
            R = load(fullfile(d, sprintf('ROM_%sGA_Phi%03d_Q1000_K10.mat', methods{j}, m_list(i))), 'y_contact');
            for w = 1:numel(cfgs(k).T_w)
                keep = F.t(:)' <= cfgs(k).T_w(w) + 1e-12;
                Yf = []; Yr = [];
                for f = C.active_labels(:)'
                    a = ax_dir{C.Interfaces.(f{1}).dir};
                    Yf = [Yf; F.y_contact.(f{1}).(a)(:, keep)]; %#ok<AGROW>
                    Yr = [Yr; R.y_contact.(f{1}).(a)(:, keep)]; %#ok<AGROW>
                end
                D(k).gre(w, i, j) = 100 * norm(Yf - Yr, 'fro') / norm(Yf, 'fro');
            end
        end
    end
    fprintf('%s: T_w = %s us, FOM impacts %s\n', cfgs(k).folder, mat2str(1e6 * cfgs(k).T_w), mat2str(D(k).n_imp));
end
save(fullfile(out_dir, [out_name '_data.mat']), 'D', 'cfgs', 'm_list', 'methods');

%% --- Figure -----------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 10.5]);
tl = tiledlayout(fig, 21, numel(cfgs), 'TileSpacing', 'compact', 'Padding', 'compact');
ls = {'--', '-'}; face = {'w', []}; axt = gobjects(1, numel(cfgs));
for k = 1:numel(cfgs)
    % top: tracking time
    ax = nexttile(tl, k, [10 1]); axt(k) = ax;
    y = nan(numel(m_list), numel(methods)); y10 = y;
    for j = 1:numel(methods)
        for i = 1:numel(m_list)
            r = D(k).T.rom == sprintf('%s Phi%d', methods{j}, m_list(i));
            y(i, j) = D(k).T.T_1_us(r); y10(i, j) = D(k).T.T_10_us(r);
        end
    end
    % 10 % band (light) behind the 1 % band (full colour)
    b10 = bar(ax, 1:numel(m_list), y10, 0.8, 'EdgeColor', 'none'); hold(ax, 'on');
    bh  = bar(ax, 1:numel(m_list), y, 0.8, 'EdgeColor', 'none');
    for j = 1:numel(methods)
        c = col.(methods{j});
        b10(j).FaceColor = 0.35 * c + 0.65; b10(j).HandleVisibility = 'off';
        bh(j).FaceColor = c; bh(j).DisplayName = lbl.(methods{j});
    end
    set(ax, 'XTick', 1:numel(m_list), 'XTickLabel', arrayfun(@num2str, m_list, 'UniformOutput', false));
    ylim(ax, [0 1.08 * max(y10(:))]);
    title(ax, sprintf('(%s) %s', panel(k), cfgs(k).name), 'Interpreter', 'latex', ...
        'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    if k == 1, ylabel(ax, 'tracking time [$\mu$s]', 'Interpreter', 'latex'); end
    xlabel(ax, '$m$', 'Interpreter', 'latex');
    style(ax, fs, 'y');
    if k == 1
        patch(ax, NaN, NaN, [0.3 0.3 0.3], 'EdgeColor', 'none', 'DisplayName', 'within 1\,\% (dark)');
        patch(ax, NaN, NaN, 0.35 * [0.3 0.3 0.3] + 0.65, 'EdgeColor', 'none', 'DisplayName', 'within 10\,\% (light)');
        lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
            'Box', 'off', 'NumColumns', 5);
        lg.Layout.Tile = 'north';
    end

    % bottom: GRE on two windows
    ax = nexttile(tl, 11 * numel(cfgs) + k, [10 1]); hold(ax, 'on');
    for j = 1:numel(methods)
        c = col.(methods{j});
        for w = 1:2
            fc = face{w}; if isempty(fc), fc = c; end
            plot(ax, 1:numel(m_list), max(D(k).gre(w, :, j), 1e-3), ls{w}, 'Color', c, 'LineWidth', 1.1, ...
                'Marker', mk.(methods{j}), 'MarkerSize', 4.5, 'MarkerFaceColor', fc, 'HandleVisibility', 'off');
        end
    end
    set(ax, 'YScale', 'log', 'XTick', 1:numel(m_list), 'YTick', 10.^(-3:1:2), ...
        'XTickLabel', arrayfun(@num2str, m_list, 'UniformOutput', false));
    xlim(ax, [0.6 numel(m_list) + 0.4]); ylim(ax, [1e-3 1e2]);
    xlabel(ax, '$m$', 'Interpreter', 'latex');
    if k == 1, ylabel(ax, 'GRE on $T_w$ [\%]', 'Interpreter', 'latex'); end
    title(ax, {sprintf('$T_w = %g$ / $%g\\,\\mu$s', 1e6 * cfgs(k).T_w), ...
        sprintf('%d / %d impacts', D(k).n_imp)}, 'Interpreter', 'latex', 'FontSize', fs - 1, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    style(ax, fs, 'y');
    if k == 1
        plot(ax, NaN, NaN, '--', 'Color', [0.3 0.3 0.3], 'Marker', 'o', 'MarkerFaceColor', 'w', 'DisplayName', 'short $T_w$');
        plot(ax, NaN, NaN, '-', 'Color', [0.3 0.3 0.3], 'Marker', 'o', 'MarkerFaceColor', [0.3 0.3 0.3], 'DisplayName', 'long $T_w$');
        lg2 = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off', 'Units', 'normalized');
        ax_gre = ax;
    end
end
nc = numel(cfgs);
ax_sp = nexttile(tl, 10 * nc + 1, [1 nc]); axis(ax_sp, 'off');                  % empty strip between the two rows
drawnow;
lg2.Units = 'normalized'; ax_gre.Units = 'normalized'; axt(1).Units = 'normalized';
y_lo = ax_gre.Position(2) + ax_gre.Position(4) + ax_gre.TightInset(4);          % top of the titles of the lower row
y_hi = axt(1).Position(2) - axt(1).TightInset(2);                               % bottom of the x labels of the upper row
lp = lg2.Position; lg2.Position = [0.5 - lp(3) / 2, y_hi - 0.60 * (y_hi - y_lo) - lp(4) / 2, lp(3), lp(4)];   % legend of the GRE panels, between the rows
yl = cell2mat(arrayfun(@(a) ylim(a), axt(:), 'UniformOutput', false));
set(axt, 'YLim', [0 max(yl(:, 2))]);      % tracking-time panels on the same scale
exportgraphics(fig, fullfile(out_dir, [out_name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, [out_name '.png']), 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', fullfile(out_dir, out_name));

%% =====================================================================
function style(ax, fs, grid_axis)
    set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
    if strcmp(grid_axis, 'y'), set(ax, 'YGrid', 'on'); end
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
end
