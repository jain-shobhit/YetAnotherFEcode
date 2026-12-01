%% =====================================================================
%  INTERFACE REDUCTION FIGURE - Section "Two-Dimensional Structures"
%
%  val_2d_ir_<cfg>   one file per configuration. Columns: CB and RM, both at
%                    their m*. Rows against n_L:
%                      1  tracking time within 1 % (full bars) and 10 % (light
%                         bars behind them)
%                      2  GRE on a short (dashed, open markers) and a long
%                         (solid, filled markers) window T_w, log scale
%                    Each panel: IR and IR-SC, and the full-interface CMS at
%                    m* (grey dashed line).
%
%  rho_p = max penetration of the ROM / max penetration of the FOM over the
%  long window (field `pen` of y_contact, all contact nodes; 1 = exact) is
%  still computed and printed in the console table, but no longer plotted:
%  the penetration is f/k, i.e. the peak contact force, which on the flat
%  impacts depends on the micro-contacts and is not a reliable metric.
%  GRE as in test_04_postProcessing: contact DOFs along each face's
%  direction, Frobenius norm over the window. The windows are the ones of
%  test_04_cmsFigure.
%
%  Mesh names follow the thesis: V1 = DummyStructureAbaqus_V4, V2 = _V5.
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
    'name',   {'V1, $0^\circ$', 'V1, $45^\circ$', 'V2, $0^\circ$', 'V2, $45^\circ$'}, ...
    'tag',    {'V1_dir000', 'V1_dir045', 'V2_dir000', 'V2_dir045'}, ...
    'T_w',    {[25 75] * 1e-6, [25 75] * 1e-6, [10 30] * 1e-6, [50 100] * 1e-6}, ...
    'ycap',   {Inf, Inf, Inf, Inf});  % no cap: the tracking-time axes show everything
methods = {'CB', 'Rubin'};
lbl = struct('CB', 'CB', 'Rubin', 'RM');
c_ir = [0.70 0.20 0.50];            % IR
c_sc = [0.10 0.20 0.50];            % IR-SC
c_cms = [0.35 0.35 0.35];           % full-interface CMS
out_dir = fullfile(test_root, 'figures');
fs = 8;
panel = 'ab';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
ax_dir = {'X', 'Y'};

for k = 1:numel(cfgs)
    d = fullfile(test_root, 'results', 'THESIS', cfgs(k).folder);
    T = readtable(fullfile(d, 'tracking_time.csv'), 'TextType', 'string');
    C = load(fullfile(d, 'run_config.mat'), 'Interfaces', 'active_labels');
    F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'), 't', 'y_contact');
    keep = arrayfun(@(tw) F.t(:)' <= tw + 1e-12, cfgs(k).T_w, 'UniformOutput', false);
    pF = max_pen(F.y_contact, keep{2});

    S = struct();
    for j = 1:numel(methods)
        m = methods{j};
        f = dir(fullfile(d, sprintf('ROM_%sIRGGA_Phi*_CC*_Q1000_K10.mat', m)));
        tk = regexp(f(1).name, '_Phi(\d+)_', 'tokens', 'once'); phi = str2double(tk{1});
        cc = sort(cellfun(@(s) str2double(regexp(s, '_CC(\d+)_', 'tokens', 'once')), {f.name}));
        S.(m).phi = phi; S.(m).n_L = cc;
        for v = {'base', 'IR', 'SC'}
            if strcmp(v{1}, 'base'), files = {sprintf('ROM_%sGA_Phi%03d_Q1000_K10.mat', m, phi)}; trk = {sprintf('%s Phi%d', m, phi)};
            else
                tag = ternary(strcmp(v{1}, 'IR'), 'IRG', 'IRGSC');
                files = arrayfun(@(c) sprintf('ROM_%s%sGA_Phi%03d_CC%03d_Q1000_K10.mat', m, tag, phi, c), cc, 'UniformOutput', false);
                trk = arrayfun(@(c) sprintf('%s%s Phi%d CC%d', m, tag, phi, c), cc, 'UniformOutput', false);
            end
            n = numel(files); q.T1 = nan(1, n); q.T10 = nan(1, n); q.gre = nan(2, n); q.rho = nan(1, n);
            for i = 1:n
                q.T1(i) = T.T_1_us(T.rom == trk{i}); q.T10(i) = T.T_10_us(T.rom == trk{i});
                R = load(fullfile(d, files{i}), 'y_contact');
                for w = 1:2
                    Yf = []; Yr = [];
                    for fc = C.active_labels(:)'
                        a = ax_dir{C.Interfaces.(fc{1}).dir};
                        Yf = [Yf; F.y_contact.(fc{1}).(a)(:, keep{w})]; %#ok<AGROW>
                        Yr = [Yr; R.y_contact.(fc{1}).(a)(:, keep{w})]; %#ok<AGROW>
                    end
                    q.gre(w, i) = 100 * norm(Yf - Yr, 'fro') / norm(Yf, 'fro');
                end
                q.rho(i) = max_pen(R.y_contact, keep{2}) / pF;
            end
            S.(m).(v{1}) = q;
        end
    end

    % --- table for choosing the configuration ---
    fprintf('\n== %s  (T_w = %s us, FOM max pen %.3g um)\n', cfgs(k).folder, mat2str(1e6 * cfgs(k).T_w), 1e6 * pF);
    for j = 1:numel(methods)
        s = S.(methods{j});
        fprintf('  %-5s m*=%d  n_L: %s\n', methods{j}, s.phi, mat2str(s.n_L));
        for v = {'base', 'IR', 'SC'}
            q = s.(v{1});
            fprintf('    %-4s T1 %s | GREs %s | GREl %s | rho %s\n', v{1}, mat2str(round(q.T1, 1)), ...
                mat2str(round(q.gre(1, :), 3)), mat2str(round(q.gre(2, :), 3)), mat2str(round(q.rho, 2)));
        end
    end

    % --- figure ---
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 14 10]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    yl = {'tracking time [$\mu$s]', 'GRE on $T_w$ [\%]'};
    for r = 1:2
        for j = 1:numel(methods)
            s = S.(methods{j}); x = 1:numel(s.n_L);
            ax = nexttile(tl, (r - 1) * 2 + j); hold(ax, 'on');
            switch r
                case 1
                    % 10 % band (light) behind the 1 % band (full colour)
                    b10 = bar(ax, x, [s.IR.T10; s.SC.T10]', 0.8, 'EdgeColor', 'none');
                    b10(1).FaceColor = tint(c_ir); b10(2).FaceColor = tint(c_sc);
                    bh = bar(ax, x, [s.IR.T1; s.SC.T1]', 0.8, 'EdgeColor', 'none');
                    bh(1).FaceColor = c_ir; bh(2).FaceColor = c_sc;
                    yline(ax, s.base.T10, '--', 'Color', tint(c_cms), 'LineWidth', 1.1);
                    yline(ax, s.base.T1, '--', 'Color', c_cms, 'LineWidth', 1.1);
                    ytop = min(1.12 * max([s.IR.T10 s.SC.T10 s.base.T10]), cfgs(k).ycap);
                    ylim(ax, [0 ytop]);
                    if s.base.T10 > ytop     % CMS line off scale
                        text(ax, 0.55, 0.97 * ytop, sprintf('$\\uparrow$ CMS, 10\\,\\%%: %.0f\\,$\\mu$s', s.base.T10), ...
                            'Interpreter', 'latex', 'FontSize', fs - 1.5, 'VerticalAlignment', 'top', 'Color', tint(c_cms) * 0.6);
                    end
                    for b = 1:2              % light bars off scale
                        v10 = [s.IR.T10; s.SC.T10]; v10 = v10(b, :);
                        for i = find(v10 > ytop)
                            text(ax, b10(b).XEndPoints(i), 0.97 * ytop, sprintf('$\\uparrow$ %.0f', v10(i)), ...
                                'Interpreter', 'latex', 'FontSize', fs - 1.5, 'HorizontalAlignment', 'center', ...
                                'VerticalAlignment', 'top', 'Color', [0.2 0.2 0.2]);
                        end
                    end
                case 2
                    for w = 1:2
                        ls = ternary(w == 1, '--', '-');
                        for v = {'IR', c_ir; 'SC', c_sc}'
                            fcol = ternary(w == 1, 'w', v{2});
                            plot(ax, x, max(s.(v{1}).gre(w, :), 1e-3), ls, 'Color', v{2}, 'LineWidth', 1.1, ...
                                'Marker', 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', fcol);
                        end
                        yline(ax, max(s.base.gre(w), 1e-3), ls, 'Color', c_cms, 'LineWidth', 0.9);
                    end
                    set(ax, 'YScale', 'log'); ylim(ax, [1e-3 1e2]); set(ax, 'YTick', 10.^(-3:1:2));
                case 3
                    plot(ax, x, s.IR.rho, '-', 'Color', c_ir, 'LineWidth', 1.1, 'Marker', 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', c_ir);
                    plot(ax, x, s.SC.rho, '-', 'Color', c_sc, 'LineWidth', 1.1, 'Marker', 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', c_sc);
                    yline(ax, s.base.rho, '--', 'Color', c_cms, 'LineWidth', 1.1);
                    yline(ax, 1, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);
            end
            set(ax, 'XTick', x, 'XTickLabel', arrayfun(@num2str, s.n_L, 'UniformOutput', false), ...
                'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
                'LineWidth', 0.6, 'YGrid', 'on', 'GridAlpha', 0.12);
            xlim(ax, [0.5 numel(x) + 0.5]);
            if r == 1
                title(ax, sprintf('(%s) %s, $m^* = %d$', panel(j), lbl.(methods{j}), s.phi), 'Interpreter', 'latex', ...
                    'FontSize', fs, 'FontWeight', 'normal'); ax.TitleHorizontalAlignment = 'left';
            end
            if r == 2, xlabel(ax, '$n_L$', 'Interpreter', 'latex'); end
            if j == 1, ylabel(ax, yl{r}, 'Interpreter', 'latex'); end
            if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
            if r == 1 && j == 1, ax_leg = ax; bh_leg = bh; end
            if r == 3
                lo = min([s.IR.rho s.SC.rho s.base.rho 1]); hi = max([s.IR.rho s.SC.rho s.base.rho 1]);
                ylim(ax, [lo - 0.08 * (hi - lo) - 0.01, hi + 0.08 * (hi - lo) + 0.01]);
            end
        end
    end
    gc = [0.3 0.3 0.3];
    hC = plot(ax_leg, NaN, NaN, '--', 'Color', c_cms, 'LineWidth', 1.1);
    hS = plot(ax_leg, NaN, NaN, '--o', 'Color', gc, 'MarkerFaceColor', 'w', 'MarkerSize', 4);
    hL = plot(ax_leg, NaN, NaN, '-o', 'Color', gc, 'MarkerFaceColor', gc, 'MarkerSize', 4);
    hD = patch(ax_leg, NaN, NaN, gc, 'EdgeColor', 'none');
    hT = patch(ax_leg, NaN, NaN, tint(gc), 'EdgeColor', 'none');
    lg = legend(ax_leg, [bh_leg(1) bh_leg(2) hD hT hC hS hL], {'IR', 'IR-SC', 'within 1\,\%', 'within 10\,\%', 'CMS, full interface', ...
        sprintf('GRE, $T_w = %g\\,\\mu$s', 1e6 * cfgs(k).T_w(1)), ...
        sprintf('GRE, $T_w = %g\\,\\mu$s', 1e6 * cfgs(k).T_w(2))}, ...
        'Interpreter', 'latex', 'FontSize', fs - 1, 'Orientation', 'horizontal', 'Box', 'off', 'NumColumns', 4);
    lg.Layout.Tile = 'north';
    title(tl, cfgs(k).name, 'Interpreter', 'latex', 'FontSize', fs);
    base = fullfile(out_dir, ['val_2d_ir_' cfgs(k).tag]);
    exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [base '.png'], 'Resolution', 300);
    fprintf('  %s.{pdf,png}\n', base);
    save(fullfile(out_dir, ['val_2d_ir_data_' cfgs(k).tag '.mat']), 'S', 'cfgs');
end

%% =====================================================================
function c = tint(c)
    c = 0.35 * c + 0.65;            % light tint of a colour, for the 10 % band
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end

function p = max_pen(yc, keep)
    p = 0;
    for f = fieldnames(yc)'
        p = max(p, max(yc.(f{1}).pen(:, keep), [], 'all'));
    end
end
