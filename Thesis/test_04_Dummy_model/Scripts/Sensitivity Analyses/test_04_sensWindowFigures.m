%% =====================================================================
%  SENSITIVITY FIGURES, SHORT WINDOWS - 2D benchmark V5, one per damping value
%
%  Same layout as the 2D validation figures (test_04_cmsFigure). One figure per
%  beta, one column per shock amplitude, against k_mult:
%    top     tracking time over the whole transient: first time GRE(t) exceeds
%            1 % (full colour) and 10 % (light) behind it; the black line is
%            the end of the run = tracked all through
%    bottom  GRE over two windows T_w of the FOM impacts: short = first 2
%            impacts (dashed, open markers), long = first 3 (4 at 3e5 g, where
%            the 3rd and 4th are almost simultaneous) (solid, filled markers)
%  Window N goes from t = 0 to the onset of the first FOM impact after the N-th
%  one (the rebound of the N-th impact is inside). T_w in the titles is the
%  median over k_mult, since the FOM, hence the window, changes with k_mult.
%  GRE below 1e-3 % is drawn at 1e-3 %.
%
%  Output: figures/sens_V5_windows_<beta tag>.{pdf,png}
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

T = readtable(fullfile(test_root, 'results', 'Sens2D_V5', 'summary.csv'), 'TextType', 'string');
T.Properties.VariableNames{1} = 'cname';          % 'case' is a reserved word
G = T(~contains(T.cname, 'b3D'), :);

ks     = [0.05, 0.5, 2, 10];
amps   = [1e5, 3e5];
nlong  = [3, 4];                                  % impacts of the long window, per amplitude
nshort = 2;
models = {'MT', 'RubinIR', 'RubinSC', 'Rubin'};
sty.MT      = struct('c', [0.165 0.471 0.839], 'm', '^', 'name', 'MT');
sty.RubinIR = struct('c', [0.922 0.408 0.204], 'm', 's', 'name', 'RM-IR');
sty.RubinSC = struct('c', [0.384 0.314 0.839], 'm', 'd', 'name', 'RM-IR-SC');
sty.Rubin   = struct('c', [0.106 0.686 0.478], 'm', 'o', 'name', 'RM');
% beta [s], case-name tag, Q at 50 MHz (zeta = beta pi f)
betas = struct('tag', {'b16', 'b150', 'b1000'}, ...
               'tex', {'1.6\cdot10^{-11}', '1.5\cdot10^{-10}', '10^{-9}'}, ...
               'Q',   {200, 21, 3.2});
fs = 8; panel = 'ab'; tmax = 100;
nm = numel(models);
grey = [0.3 0.3 0.3];

for ib = 1:numel(betas)
    Gb = G(contains(G.cname, ['_' betas(ib).tag '_']), :);
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17 10]);
    tl  = tiledlayout(fig, 2, numel(amps), 'TileSpacing', 'compact', 'Padding', 'compact');
    for ia = 1:numel(amps)
        mant = amps(ia) / 10^floor(log10(amps(ia)));
        if mant == 1, amp_tex = sprintf('10^{%d}', floor(log10(amps(ia))));
        else, amp_tex = sprintf('%g\\cdot10^{%d}', mant, floor(log10(amps(ia)))); end
        Gf = sprintf('gre_w%d', nlong(ia));

        % ---- top: tracking time, 10 % band (light) behind the 1 % band
        ax = nexttile(tl, ia);
        y1 = nan(numel(ks), nm); y10 = y1;
        for im = 1:nm
            for ik = 1:numel(ks)
                r = Gb(Gb.model == models{im} & Gb.A_g == amps(ia) & Gb.k_mult == ks(ik), :);
                y1(ik, im)  = min(r.t_track_us, tmax);
                y10(ik, im) = min(r.t_track10_us, tmax);
            end
        end
        b10 = bar(ax, 1:numel(ks), y10, 0.8, 'EdgeColor', 'none'); hold(ax, 'on');
        bh  = bar(ax, 1:numel(ks), y1,  0.8, 'EdgeColor', 'none');
        for im = 1:nm
            c = sty.(models{im}).c;
            b10(im).FaceColor = 0.35 * c + 0.65; b10(im).HandleVisibility = 'off';
            bh(im).FaceColor = c; bh(im).DisplayName = sty.(models{im}).name;
        end
        plot(ax, [0.4 numel(ks) + 0.6], tmax * [1 1], '-', 'Color', 'k', 'LineWidth', 1.2, ...
            'DisplayName', 'end of run');
        set(ax, 'XTick', 1:numel(ks), 'XTickLabel', {'0.05', '0.5', '2', '10'}, 'XLim', [0.4 numel(ks) + 0.6]);
        ylim(ax, [0, 1.08 * tmax]);
        title(ax, sprintf('(%s) $%s$ g', panel(ia), amp_tex), 'Interpreter', 'latex', ...
            'FontSize', fs, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        if ia == 1, ylabel(ax, 'tracking time [$\mu$s]', 'Interpreter', 'latex'); end
        style(ax, fs);
        if ia == 1
            patch(ax, NaN, NaN, grey, 'EdgeColor', 'none', 'DisplayName', 'within 1\,\% (dark)');
            patch(ax, NaN, NaN, 0.35 * grey + 0.65, 'EdgeColor', 'none', 'DisplayName', 'within 10\,\% (light)');
            plot(ax, NaN, NaN, '--', 'Color', grey, 'Marker', 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', 'w', ...
                'DisplayName', 'short $T_w$');
            plot(ax, NaN, NaN, '-', 'Color', grey, 'Marker', 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', grey, ...
                'DisplayName', 'long $T_w$');
            lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', ...
                'Box', 'off', 'NumColumns', 5);
            lg.Layout.Tile = 'north';
        end

        % ---- bottom: GRE on the two windows
        ax = nexttile(tl, numel(amps) + ia); hold(ax, 'on');
        for im = 1:nm
            s = sty.(models{im});
            vs = nan(size(ks)); vl = vs;
            for ik = 1:numel(ks)
                r = Gb(Gb.model == models{im} & Gb.A_g == amps(ia) & Gb.k_mult == ks(ik), :);
                vs(ik) = max(r.(sprintf('gre_w%d', nshort)), 1e-3);
                vl(ik) = max(r.(Gf), 1e-3);
            end
            plot(ax, 1:numel(ks), vs, '--', 'Color', s.c, 'LineWidth', 1.1, 'Marker', s.m, ...
                'MarkerSize', 4.5, 'MarkerFaceColor', 'w', 'HandleVisibility', 'off');
            plot(ax, 1:numel(ks), vl, '-', 'Color', s.c, 'LineWidth', 1.1, 'Marker', s.m, ...
                'MarkerSize', 4.5, 'MarkerFaceColor', s.c, 'HandleVisibility', 'off');
        end
        set(ax, 'YScale', 'log', 'XTick', 1:numel(ks), 'YTick', 10.^(-3:2), ...
            'XTickLabel', {'0.05', '0.5', '2', '10'});
        xlim(ax, [0.6 numel(ks) + 0.4]); ylim(ax, [1e-3 1e2]);
        xlabel(ax, '$k_\mathrm{mult}$', 'Interpreter', 'latex');
        if ia == 1, ylabel(ax, 'GRE on $T_w$ [\%]', 'Interpreter', 'latex'); end
        sel = Gb.model == "Rubin" & Gb.A_g == amps(ia);
        title(ax, {sprintf('$T_w \\approx %g$ / $%g\\,\\mu$s', round(median(Gb.W2_us(sel))), ...
            round(median(Gb.(sprintf('W%d_us', nlong(ia)))(sel)))), ...
            sprintf('%d / %d impacts', nshort, nlong(ia))}, ...
            'Interpreter', 'latex', 'FontSize', fs - 1, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        style(ax, fs);
    end
    title(tl, sprintf('$\\beta = %s$ s  ($Q \\approx %g$ at 50 MHz), $m = 200$, $n_L = 16$', ...
        betas(ib).tex, betas(ib).Q), 'Interpreter', 'latex', 'FontSize', fs + 1);

    out = fullfile(test_root, 'figures', ['sens_V5_windows_' betas(ib).tag]);
    if ~exist(fileparts(out), 'dir'), mkdir(fileparts(out)); end
    exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
    exportgraphics(fig, [out '.png'], 'Resolution', 300);
    fprintf('Saved %s.{pdf,png}\n', out);
    close(fig);
end

%% =====================================================================
function style(ax, fs)
    set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06, 'YGrid', 'on');
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
end
