%% =====================================================================
%  SENSITIVITY FIGURE - 2D benchmark V5, contact stiffness x damping x shock
%
%  Reads results/Sens2D_V5/summary.csv (sens_analyse) and
%  results/Sens2D_V5_force/summary_eI.csv (sens_force_analyse) and draws, for each
%  reduced model, the two measures that survive the chaotic dynamics:
%    left    tracking time: how long GRE(t) against the FOM stays below 1 %
%    right   e_I, the error on the impulse per node over the first two impacts
%            (relative 2-norm of the difference of the impulses per contact node
%            from t = 0 to 2 us after the end of the second FOM impact), the same
%            quantity as in the impact tables of the validation chapter
%  against the contact stiffness k_mult, one row per shock amplitude.
%
%  Line = median over the three damping values (beta 1.6e-11, 1.5e-10, 1e-9 s),
%  band = their range. In the right panels a hollow marker means that in the
%  median case the ROM does not have exactly 2 impacts in the e_I window (a
%  different sequence of impacts). Errors below 1e-3 % are drawn at 1e-3 %.
%
%  Output: figures/sens_V5_k.{pdf,png}
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

T = readtable(fullfile(test_root, 'results', 'Sens2D_V5', 'summary.csv'), 'TextType', 'string');
T.Properties.VariableNames{1} = 'cname';          % 'case' is a reserved word
is3D = contains(T.cname, 'b3D');
G = T(~is3D, :);                                   % the grid (the 3D damping law runs are not drawn)
E = readtable(fullfile(test_root, 'results', 'Sens2D_V5_force', 'summary_eI.csv'), 'TextType', 'string');
E.Properties.VariableNames{1} = 'cname';

ks     = [0.05, 0.5, 2, 10];
amps   = [1e5, 3e5];
models = {'MT', 'RubinIR', 'RubinSC', 'Rubin'};
sty.MT      = struct('c', [0.165 0.471 0.839], 'm', '^', 'name', 'MT');
sty.RubinIR = struct('c', [0.922 0.408 0.204], 'm', 's', 'name', 'RM-IR');
sty.RubinSC = struct('c', [0.384 0.314 0.839], 'm', 'd', 'name', 'RM-IR-SC');
sty.Rubin   = struct('c', [0.106 0.686 0.478], 'm', 'o', 'name', 'RM');
fs = 8;
out = fullfile(test_root, 'figures', 'sens_V5_k');

metrics = struct('field', {'t_track_us', 'eI_pct'}, ...
                 'ylab',  {'Tracking time [$\mu$s]', '$e_I$ [\%]'}, ...
                 'name',  {'tracking time', 'impulse error $e_I$'});

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17 12.5]);
tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
panel = 'abcd'; ip = 0;
hleg = gobjects(0); lleg = {};
for ia = 1:numel(amps)
    for im = 1:numel(metrics)
        ip = ip + 1;
        ax = nexttile(tl); hold(ax, 'on');
        isTrack = im == 1;
        for m = models
            s = sty.(m{1});
            med = nan(size(ks)); lo = med; hi = med; nI = med;
            for ik = 1:numel(ks)
                if isTrack, S = G; else, S = E; end
                r = S(S.model == m{1} & S.A_g == amps(ia) & S.k_mult == ks(ik), :);
                v = r.(metrics(im).field);
                if isTrack, v(isinf(v)) = 100; else, v = max(v, 1e-3); end
                med(ik) = median(v, 'omitnan'); lo(ik) = min(v); hi(ik) = max(v);
                if ~isTrack, nI(ik) = median(r.n_win); end
            end
            patch(ax, [ks fliplr(ks)], [lo fliplr(hi)], s.c, 'FaceAlpha', 0.15, ...
                'EdgeColor', 'none', 'HandleVisibility', 'off');
            h = plot(ax, ks, med, '-', 'Color', s.c, 'LineWidth', 1.2, 'HandleVisibility', 'off');
            for ik = 1:numel(ks)
                if isTrack || nI(ik) == 2, mf = s.c; else, mf = 'w'; end
                plot(ax, ks(ik), med(ik), s.m, 'Color', s.c, 'MarkerFaceColor', mf, ...
                    'MarkerSize', 5, 'LineWidth', 1.0, 'HandleVisibility', 'off');
            end
            if ip == 1
                hleg(end+1) = plot(ax, NaN, NaN, [s.m '-'], 'Color', s.c, 'MarkerFaceColor', s.c, ...
                    'MarkerSize', 5, 'LineWidth', 1.2); %#ok<SAGROW>
                lleg{end+1} = s.name; %#ok<SAGROW>
            end
        end
        if ip == 1
            hleg(end+1) = patch(ax, NaN, NaN, [0.5 0.5 0.5], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
            lleg{end+1} = 'range over $\beta$';
        end
        set(ax, 'XScale', 'log', 'XTick', ks, 'XTickLabel', {'0.05', '0.5', '2', '10'}, ...
            'XMinorTick', 'off', 'XMinorGrid', 'off');
        xlim(ax, [0.035 14]);
        if isTrack
            ylim(ax, [0 108]);
            yline(ax, 100, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.0);
            text(ax, 0.04, 94, 'end of the run', 'Interpreter', 'latex', 'FontSize', fs - 1, ...
                'Color', [0.35 0.35 0.35], 'VerticalAlignment', 'top');
        else
            set(ax, 'YScale', 'log', 'YTick', 10.^(-3:2));
            ylim(ax, [1e-3 1e2]);
        end
        ylabel(ax, metrics(im).ylab, 'Interpreter', 'latex');
        if ia == 2
            xlabel(ax, '$k_\mathrm{mult}$', 'Interpreter', 'latex');
        end
        mant = amps(ia) / 10^floor(log10(amps(ia)));
        if mant == 1, amp_tex = sprintf('10^{%d}', floor(log10(amps(ia))));
        else, amp_tex = sprintf('%g\\cdot10^{%d}', mant, floor(log10(amps(ia)))); end
        title(ax, sprintf('(%s) %s, $%s$ g', panel(ip), metrics(im).name, amp_tex), ...
            'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
            'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
        if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
        if ip == 1, ax1 = ax; end
    end
end
lg = legend(ax1, hleg, lleg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
    'NumColumns', 3, 'Box', 'off');
lg.Layout.Tile = 'north';
title(tl, '$m = 200$, $n_L = 16$', 'Interpreter', 'latex', 'FontSize', fs + 1);

if ~exist(fileparts(out), 'dir'), mkdir(fileparts(out)); end
exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [out '.png'], 'Resolution', 300);
fprintf('Saved %s.{pdf,png}\n', out);
