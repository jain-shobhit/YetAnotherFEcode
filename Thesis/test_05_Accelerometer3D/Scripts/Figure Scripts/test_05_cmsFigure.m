%% =====================================================================
%  CMS FIGURE - 3D accelerometer, coarse mesh, h = 0.25 ns, 15 us
%
%  camp3D_cms_2row   one column per simulation, MT / RM against m, same
%                    layout as the 2D figure (test_04_cmsFigure):
%                      top     tracking time within 1 % (full bars) and
%                              10 % (light bars behind them)
%                      bottom  GRE on two windows T_w (lines), a short one
%                              (dashed, open markers) and a long one (solid)
%
%  The windows stay inside the predictability horizon: Sim1 (10^6 g along
%  -z) diverges after ~5-7 us for every perturbation, step included, so its
%  windows end at 4 us; Sim2 (3*10^5 g along +z) is predictable over the
%  whole run. Impacts counted on the FOM with contact_impacts (one per face
%  and burst). GRE and tracking time as in test_05_campaignFigures: normal
%  displacement of every contact node; error(t) = ||u_ROM - u_FOM|| /
%  max_t ||u_FOM||, tracking time = first crossing of the tolerance.
%  CB is left out of the 3D campaign.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
cfgs = struct( ...
    'folder', {'Campaign3D_Sim1_h025', 'Campaign3D_Sim2_h025'}, ...
    'name',   {'D, $10^6$ g', 'U, $3\cdot10^5$ g'}, ...
    'm_list', {[100 200 400 1000 2000], [100 200 400 1000]}, ...
    'T_w',    {[2 4] * 1e-6, [6 15] * 1e-6});
out_name = 'camp3D_cms_2row';
methods = {'MT', 'Rubin'};
lbl = struct('MT', 'MT', 'Rubin', 'RM');
col = struct('MT', [0.165 0.471 0.839], 'Rubin', [0.106 0.686 0.478]);
mk  = struct('MT', '^', 'Rubin', 'o');
tols = [0.01 0.10];
fom_name = 'FOMGA_Q5_K0.003125.mat';
rom_name = @(model, m) sprintf('ROM_%sGA_Phi%03d_Q5_K0.003125.mat', model, m);
gap_merge = 100e-9;                 % micro-contacts of one impact
out_dir = fullfile(test_root, 'figures');
fs = 8;
panel = 'ab';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% --- Data -------------------------------------------------------------
D = struct();
for k = 1:numel(cfgs)
    d = fullfile(test_root, 'results', 'THESIS', cfgs(k).folder);
    F = load(fullfile(d, fom_name), 't', 'y_contact', 'contact_force');
    ev = contact_impacts(F.contact_force, gap_merge);
    D(k).n_imp = arrayfun(@(tw) nnz([ev.t_start] < tw), cfgs(k).T_w);
    D(k).t_end = 1e6 * F.t(end);
    t = F.t(:)'; Yf = stack_normal(F.y_contact);
    nm = numel(cfgs(k).m_list);
    D(k).gre   = nan(numel(cfgs(k).T_w), nm, numel(methods));
    D(k).track = nan(numel(tols), nm, numel(methods));
    for j = 1:numel(methods)
        for i = 1:nm
            R = load(fullfile(d, rom_name(methods{j}, cfgs(k).m_list(i))), 'y_contact');
            Yr = stack_normal(R.y_contact);
            for w = 1:numel(cfgs(k).T_w)
                keep = t <= cfgs(k).T_w(w) + 1e-12;
                D(k).gre(w, i, j) = 100 * norm(Yf(:, keep) - Yr(:, keep), 'fro') / norm(Yf(:, keep), 'fro');
            end
            e = sqrt(sum((Yf - Yr).^2, 1)) / max(sqrt(sum(Yf.^2, 1)));
            for q = 1:numel(tols)
                n = find(e > tols(q), 1);
                if isempty(n), n = numel(t); end
                D(k).track(q, i, j) = 1e6 * t(n);
            end
        end
    end
    fprintf('%s: T_w = %s us, FOM impacts %s\n', cfgs(k).folder, mat2str(1e6 * cfgs(k).T_w), mat2str(D(k).n_imp));
end
save(fullfile(out_dir, [out_name '_data.mat']), 'D', 'cfgs', 'methods');

%% --- Figure -----------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 12 9.5]);
tl = tiledlayout(fig, 2, numel(cfgs), 'TileSpacing', 'compact', 'Padding', 'compact');
ls = {'--', '-'}; face = {'w', []};
for k = 1:numel(cfgs)
    m_list = cfgs(k).m_list; nm = numel(m_list);
    % top: tracking time
    ax = nexttile(tl, k);
    y = squeeze(D(k).track(1, :, :)); y10 = squeeze(D(k).track(2, :, :));
    % 10 % band (light) behind the 1 % band (full colour)
    b10 = bar(ax, 1:nm, y10, 0.8, 'EdgeColor', 'none'); hold(ax, 'on');
    bh  = bar(ax, 1:nm, y, 0.8, 'EdgeColor', 'none');
    for j = 1:numel(methods)
        c = col.(methods{j});
        b10(j).FaceColor = 0.35 * c + 0.65; b10(j).HandleVisibility = 'off';
        bh(j).FaceColor = c; bh(j).DisplayName = lbl.(methods{j});
    end
    % a bar reaching the end of the run never crossed the tolerance: lower bound
    yline(ax, D(k).t_end, '-', 'Color', 'k', 'LineWidth', 1.0, 'DisplayName', 'end of the run', ...
        'HandleVisibility', ternary(k == 1, 'on', 'off'));
    set(ax, 'XTick', 1:nm, 'XTickLabel', arrayfun(@num2str, m_list, 'UniformOutput', false));
    ylim(ax, [0 1.08 * D(k).t_end]);
    title(ax, sprintf('(%s) %s', panel(k), cfgs(k).name), 'Interpreter', 'latex', ...
        'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    if k == 1, ylabel(ax, 'tracking time [$\mu$s]', 'Interpreter', 'latex'); end
    style(ax, fs, 'y');
    if k == 1
        patch(ax, NaN, NaN, [0.3 0.3 0.3], 'EdgeColor', 'none', 'DisplayName', 'within 1\,\% (dark)');
        patch(ax, NaN, NaN, 0.35 * [0.3 0.3 0.3] + 0.65, 'EdgeColor', 'none', 'DisplayName', 'within 10\,\% (light)');
        lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
            'Box', 'off', 'NumColumns', 3);
        lg.Layout.Tile = 'north';
    end

    % bottom: GRE on two windows
    ax = nexttile(tl, numel(cfgs) + k); hold(ax, 'on');
    for j = 1:numel(methods)
        c = col.(methods{j});
        for w = 1:2
            fc = face{w}; if isempty(fc), fc = c; end
            plot(ax, 1:nm, max(D(k).gre(w, :, j), 1e-3), ls{w}, 'Color', c, 'LineWidth', 1.1, ...
                'Marker', mk.(methods{j}), 'MarkerSize', 4.5, 'MarkerFaceColor', fc, 'HandleVisibility', 'off');
        end
    end
    set(ax, 'YScale', 'log', 'XTick', 1:nm, 'YTick', 10.^(-3:1:2), ...
        'XTickLabel', arrayfun(@num2str, m_list, 'UniformOutput', false));
    xlim(ax, [0.6 nm + 0.4]); ylim(ax, [1e-3 1e2]);
    xlabel(ax, '$m$', 'Interpreter', 'latex');
    if k == 1, ylabel(ax, 'GRE on $T_w$ [\%]', 'Interpreter', 'latex'); end
    title(ax, {sprintf('$T_w = %g$ / $%g\\,\\mu$s', 1e6 * cfgs(k).T_w), ...
        sprintf('%d / %d impacts', D(k).n_imp)}, 'Interpreter', 'latex', 'FontSize', fs - 1, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    style(ax, fs, 'y');
    if k == 1
        plot(ax, NaN, NaN, '--', 'Color', [0.3 0.3 0.3], 'Marker', 'o', 'MarkerFaceColor', 'w', 'DisplayName', 'short $T_w$');
        plot(ax, NaN, NaN, '-', 'Color', [0.3 0.3 0.3], 'Marker', 'o', 'MarkerFaceColor', [0.3 0.3 0.3], 'DisplayName', 'long $T_w$');
        legend(ax, 'Interpreter', 'latex', 'FontSize', fs - 1, 'Location', 'southwest', 'Box', 'off');
    end
end
exportgraphics(fig, fullfile(out_dir, [out_name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, [out_name '.png']), 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', fullfile(out_dir, out_name));

%% =====================================================================
function Y = stack_normal(yc)
    Y = [];
    for f = fieldnames(yc)'
        Y = [Y; yc.(f{1}).normal]; %#ok<AGROW>
    end
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end

function style(ax, fs, grid_axis)
    set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
    if strcmp(grid_axis, 'y'), set(ax, 'YGrid', 'on'); end
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
end
