%% =====================================================================
%  TRACKING-TIME FIGURES - Section "Two-Dimensional Structures" of the thesis
%
%  val_2d_cms     tracking time within 1 % against m (bars), MT / CB / RM with
%                 the full interface, one panel per configuration.
%  val_2d_cms_10  same with the 10 % band (appendix).
%
%  Data: tracking_time.csv of each B15F campaign folder (written by
%  test_04_postProcessing). Mesh names follow the thesis: V1 = _V4, V2 = _V5.
%  A bar topped by a triangle never left the band: its height is a lower bound.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
% V2 at 0 deg: ROMs at h = 0.125 ns against the FOM at 0.25 ns (test_04_rerunV2_00_h0125).
% V2 at 45 deg: IR and IR-SC at m* = 50 for CB and RM (test_04_rerunV2_45_m50).
cfgs = struct( ...
    'folder', {'Campaign2D_B15F_V4_dir000', 'Campaign2D_B15F_V4_dir045', ...
               'Campaign2D_B15F_V5_dir000_h0125', 'Campaign2D_B15F_V5_dir045_m50'}, ...
    'name',   {'V1, $0^\circ$', 'V1, $45^\circ$', 'V2, $0^\circ$', 'V2, $45^\circ$'});
m_list  = [50 100 200 300];
methods = {'MT', 'CB', 'Rubin'};
lbl = struct('MT', 'MT', 'CB', 'CB', 'Rubin', 'RM');
col = struct('MT', [0.165 0.471 0.839], 'CB', [0.922 0.408 0.204], 'Rubin', [0.106 0.686 0.478]);
bands = {'T_1_us', 'cens_1', 'val_2d_cms', '1'; 'T_10_us', 'cens_10', 'val_2d_cms_10', '10'};
out_dir = fullfile(test_root, 'figures');
fs = 8;
panel = 'abcd';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% --- Data -------------------------------------------------------------
T = cell(1, numel(cfgs));
for k = 1:numel(cfgs)
    T{k} = readtable(fullfile(test_root, 'results', 'THESIS', cfgs(k).folder, 'tracking_time.csv'), ...
        'TextType', 'string');
end

%% --- Figures ----------------------------------------------------------
for b = 1:size(bands, 1)
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 11.5]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:numel(cfgs)
        y = nan(numel(m_list), numel(methods)); cens = false(size(y));
        for j = 1:numel(methods)
            for i = 1:numel(m_list)
                r = find(T{k}.rom == sprintf('%s Phi%d', methods{j}, m_list(i)));
                y(i, j) = T{k}.(bands{b, 1})(r);
                cens(i, j) = T{k}.(bands{b, 2})(r) > 0;
            end
        end
        ax = nexttile(tl);
        bh = bar(ax, 1:numel(m_list), y, 0.8, 'EdgeColor', 'none');
        hold(ax, 'on');
        for j = 1:numel(methods)
            bh(j).FaceColor = col.(methods{j}); bh(j).DisplayName = lbl.(methods{j});
            for i = find(cens(:, j))'
                plot(ax, bh(j).XEndPoints(i), y(i, j), 'k^', 'MarkerSize', 4, ...
                    'MarkerFaceColor', 'w', 'HandleVisibility', 'off');
            end
        end
        set(ax, 'XTick', 1:numel(m_list), 'XTickLabel', arrayfun(@num2str, m_list, 'UniformOutput', false), ...
            'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
            'LineWidth', 0.6, 'YGrid', 'on', 'GridAlpha', 0.12);
        ylim(ax, [0 1.12 * max(y(:))]);
        title(ax, sprintf('(%s) %s', panel(k), cfgs(k).name), 'Interpreter', 'latex', ...
            'FontSize', fs, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        if k > 2, xlabel(ax, '$m$', 'Interpreter', 'latex'); end
        if mod(k, 2) == 1
            ylabel(ax, sprintf('tracking time within %s\\,\\%% [$\\mu$s]', bands{b, 4}), 'Interpreter', 'latex');
        end
        if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
        if k == 1
            lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off');
            lg.Layout.Tile = 'north';
        end
        if any(cens(:)), fprintf('%s %s%%: %d censored bars\n', cfgs(k).folder, bands{b, 4}, nnz(cens)); end
    end
    exportgraphics(fig, fullfile(out_dir, [bands{b, 3} '.pdf']), 'ContentType', 'vector');
    exportgraphics(fig, fullfile(out_dir, [bands{b, 3} '.png']), 'Resolution', 300);
    fprintf('  %s.{pdf,png}\n', fullfile(out_dir, bands{b, 3}));
end

%% --- Both bands in one figure: 10 % (light) behind 1 % (full colour) ---
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 11.5]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:numel(cfgs)
    y1 = nan(numel(m_list), numel(methods)); y10 = y1;
    for j = 1:numel(methods)
        for i = 1:numel(m_list)
            r = find(T{k}.rom == sprintf('%s Phi%d', methods{j}, m_list(i)));
            y1(i, j) = T{k}.T_1_us(r); y10(i, j) = T{k}.T_10_us(r);
        end
    end
    ax = nexttile(tl);
    b10 = bar(ax, 1:numel(m_list), y10, 0.8, 'EdgeColor', 'none'); hold(ax, 'on');
    b1  = bar(ax, 1:numel(m_list), y1,  0.8, 'EdgeColor', 'none');
    for j = 1:numel(methods)
        c = col.(methods{j});
        b10(j).FaceColor = 0.35 * c + 0.65;  b10(j).HandleVisibility = 'off';
        b1(j).FaceColor = c;                 b1(j).DisplayName = lbl.(methods{j});
    end
    set(ax, 'XTick', 1:numel(m_list), 'XTickLabel', arrayfun(@num2str, m_list, 'UniformOutput', false), ...
        'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'YGrid', 'on', 'GridAlpha', 0.12);
    ylim(ax, [0 1.08 * max(y10(:))]);
    title(ax, sprintf('(%s) %s', panel(k), cfgs(k).name), 'Interpreter', 'latex', ...
        'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    if k > 2, xlabel(ax, '$m$', 'Interpreter', 'latex'); end
    if mod(k, 2) == 1, ylabel(ax, 'tracking time [$\mu$s]', 'Interpreter', 'latex'); end
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
    if k == 1
        patch(ax, NaN, NaN, [0.3 0.3 0.3], 'EdgeColor', 'none', 'DisplayName', 'within 1\,\% (dark)');
        patch(ax, NaN, NaN, 0.35 * [0.3 0.3 0.3] + 0.65, 'EdgeColor', 'none', 'DisplayName', 'within 10\,\% (light)');
        lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
            'Box', 'off', 'NumColumns', 5);
        lg.Layout.Tile = 'north';
    end
end
exportgraphics(fig, fullfile(out_dir, 'val_2d_cms_both.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, 'val_2d_cms_both.png'), 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', fullfile(out_dir, 'val_2d_cms_both'));
