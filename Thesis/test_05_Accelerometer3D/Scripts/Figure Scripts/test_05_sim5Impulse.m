function test_05_sim5Impulse()
%TEST_05_SIM5IMPULSE Impact-by-impact impulse error of every Sim5 ROM against
% the reference (Rubin phi 500, full interface).
%
% The saved contact force cannot be used: it is sampled every 10 ns on the
% output grid, while an impact is a burst of micro-contacts a few ns long,
% so a sample falls inside or outside the contact almost at random. The
% IMPULSE of an impact is measured instead as the jump of the face velocity
% across it (mean normal displacement of the face, linear fits before and
% after). It is valid for IR+SC too: outside the contact the missing -S*f
% term is zero, so the displacements there are exact.
%
% An impact is counted for a ROM only while the ROM still follows the
% reference (GRE(t) < 1 % at the end of the impact): past that the two
% trajectories hit at different times and an impact-by-impact comparison has
% no meaning. Grazing impacts, whose velocity jump is below 5 % of the
% largest, are left out: their relative error is not meaningful.
%
% Output: Sim5_impulse.csv and Sim5_impulse.{png,pdf} in the PP folder.

root = fullfile(fileparts(mfilename('fullpath')), 'results', 'Sim_5');
dat  = fullfile(root, 'Shock3D_1000000g_8.0e-06s_2026-10-16_11-52');
pp   = fullfile(root, 'PP_ref_RubinGA_Phi500_Q5_K0.000643');
ref  = load(fullfile(dat, 'ROM_RubinGA_Phi500_Q5_K0.000643.mat'), 't', 'y_contact');
t    = ref.t(:)'; dt = t(2) - t(1);
faces = fieldnames(ref.y_contact)';

% --- impacts of the reference, per face ---
merge_gap = 3;          % samples (30 ns): bursts closer than this are one impact
w_fit     = 4;          % samples per velocity fit (40 ns)
ev = struct('face', {}, 'on', {}, 'off', {}, 'dv', {});
for f = faces
    a = any(ref.y_contact.(f{1}).force > 0, 1);
    on = find(diff([0 a]) == 1); off = find(diff([a 0]) == -1);
    k = 1;                                    % merge close bursts
    while k < numel(on)
        if on(k+1) - off(k) <= merge_gap
            off(k) = off(k+1); on(k+1) = []; off(k+1) = [];
        else
            k = k + 1;
        end
    end
    for k = 1:numel(on)
        ev(end+1) = struct('face', f{1}, 'on', on(k), 'off', off(k), 'dv', NaN); %#ok<AGROW>
    end
end
[~, o] = sort([ev.on]); ev = ev(o);
for e = 1:numel(ev)
    ev(e).dv = jump(ref.y_contact.(ev(e).face).normal, ev(e).on, ev(e).off, w_fit, dt);
end
dv_max = max(abs([ev.dv]));
keep = abs([ev.dv]) >= 0.05 * dv_max;
ev = ev(keep);
fprintf('Reference: %d impacts kept (of %d), first at %.2f us, last at %.2f us\n', ...
    numel(ev), numel(keep), 1e6 * t(ev(1).on), 1e6 * t(ev(end).on));

Yr = stack(ref.y_contact); nrm = max(sqrt(sum(Yr.^2, 1)));

% --- every ROM ---
files = [dir(fullfile(dat, 'ROM_MTGA_*.mat')); dir(fullfile(dat, 'ROM_RubinIRG*.mat'))];
rows = {};
for i = 1:numel(files)
    S = load(fullfile(dat, files(i).name), 'y_contact', 'n_modes', 'n_cc');
    gt = 100 * sqrt(sum((Yr - stack(S.y_contact)).^2, 1)) / nrm;
    err = nan(1, numel(ev));
    for e = 1:numel(ev)
        if gt(min(ev(e).off + w_fit + 1, numel(t))) >= 1, break; end   % no longer tracking
        dvr = jump(S.y_contact.(ev(e).face).normal, ev(e).on, ev(e).off, w_fit, dt);
        err(e) = 100 * (dvr - ev(e).dv) / abs(ev(e).dv);
    end
    m = regexp(files(i).name, '^ROM_([A-Za-z]+)GA_', 'tokens', 'once');
    ncc = 0; if isfield(S, 'n_cc'), ncc = S.n_cc; end
    ok = ~isnan(err);
    rows(end+1, :) = {m{1}, S.n_modes, ncc, nnz(ok), err(1), median(abs(err(ok))), ...
        max(abs(err(ok)))}; %#ok<AGROW>
end
T = cell2table(rows, 'VariableNames', {'method', 'phi', 'n_cc', 'n_impacts', ...
    'err_first_pct', 'err_median_pct', 'err_max_pct'});
T.method = string(T.method);
T = sortrows(T, {'method', 'phi', 'n_cc'});
writetable(T, fullfile(pp, 'Sim5_impulse.csv'));
fprintf('\n%-11s %5s %5s | %8s | %12s %12s %10s\n', 'method', 'phi', 'n_cc', 'impacts', ...
    'first [%]', 'median [%]', 'max [%]');
for i = 1:height(T)
    fprintf('%-11s %5d %5d | %8d | %+12.2f %12.2f %10.2f\n', T.method(i), T.phi(i), T.n_cc(i), ...
        T.n_impacts(i), T.err_first_pct(i), T.err_median_pct(i), T.err_max_pct(i));
end

plot_bars(T, pp);
end

% =====================================================================
function dv = jump(Un, on, off, w, dt)
% Velocity jump of the face (mean normal displacement) across one impact.
    u = mean(Un, 1); n = numel(u);
    ib = max(1, on - 1 - w) : max(1, on - 1);
    ia = min(n, off + 1) : min(n, off + 1 + w);
    dv = slope(ia, u(ia), dt) - slope(ib, u(ib), dt);
end
function s = slope(i, u, dt)
    if numel(i) < 2, s = NaN; return; end
    p = polyfit((i - i(1)) * dt, u, 1); s = p(1);
end
function Y = stack(yc)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).normal]; %#ok<AGROW>
    end
end

function plot_bars(T, pp)
    cc = [22 44 87 175 351 702 1405];
    series = { 'RubinIRG',   500,  'IR, $\phi = 500$',     [0.922 0.408 0.204]
               'RubinIRG',   1000, 'IR, $\phi = 1000$',    [0.961 0.702 0.600]
               'RubinIRGSC', 500,  'IR+SC, $\phi = 500$',  [0.165 0.471 0.839]
               'RubinIRGSC', 1000, 'IR+SC, $\phi = 1000$', [0.584 0.737 0.918] };
    qty = { 'err_median_pct', 'median impulse error [\%]', '(a) impulse error, median over the tracked impacts'
            'n_impacts',      'impacts tracked',           '(b) impacts over which the ROM still follows the reference' };
    fs = 8;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 11], 'Visible', 'off');
    tl  = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    for q = 1:2
        ax = nexttile(tl); hold(ax, 'on');
        Y = nan(numel(cc), size(series, 1));
        for s = 1:size(series, 1)
            r = T(T.method == series{s, 1} & T.phi == series{s, 2}, :);
            [ok, loc] = ismember(cc, r.n_cc);
            Y(ok, s) = r.(qty{q, 1})(loc(ok));
        end
        b = bar(ax, Y, 'grouped', 'BarWidth', 0.85, 'EdgeColor', 'none');
        for s = 1:size(series, 1)
            b(s).FaceColor = series{s, 4}; b(s).DisplayName = series{s, 3};
        end
        mt = T(T.method == "MT", :);
        for i = 1:height(mt)
            yline(ax, mt.(qty{q, 1})(i), ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.1, ...
                'HandleVisibility', 'off');
        end
        plot(ax, NaN, NaN, ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.1, ...
            'DisplayName', 'MT, $\phi = 500, 1000$');
        if q == 1, set(ax, 'YScale', 'log'); ylim(ax, [1 20]); end
        set(ax, 'XTick', 1:numel(cc), 'XTickLabel', string(cc), 'FontSize', fs, ...
            'TickLabelInterpreter', 'latex', 'Box', 'on', 'YGrid', 'on', 'GridAlpha', 0.15, ...
            'Layer', 'top', 'LineWidth', 0.6);
        xlim(ax, [0.4 numel(cc) + 0.6]);
        ylabel(ax, qty{q, 2}, 'Interpreter', 'latex');
        title(ax, qty{q, 3}, 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        if q == 2, xlabel(ax, 'Interface modes $n_\mathrm{cc}$ (of 11240)', 'Interpreter', 'latex'); end
        if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
        if q == 1
            lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs - 1, 'Box', 'off', ...
                'Orientation', 'horizontal', 'NumColumns', 3);
            lg.Layout.Tile = 'north';
        end
    end
    exportgraphics(fig, fullfile(pp, 'Sim5_impulse.png'), 'Resolution', 300);
    exportgraphics(fig, fullfile(pp, 'Sim5_impulse.pdf'), 'ContentType', 'vector');
    fprintf('Saved %s\n', fullfile(pp, 'Sim5_impulse.png'));
end
