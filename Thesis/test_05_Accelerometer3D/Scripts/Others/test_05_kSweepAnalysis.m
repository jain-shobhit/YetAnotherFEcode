function T = test_05_kSweepAnalysis(folders)
%TEST_05_KSWEEPANALYSIS Every ROM against the FOM, for each contact stiffness.
%
%   T = TEST_05_KSWEEPANALYSIS()          all results/Shock3D_kSweep/K*_h* folders
%   T = TEST_05_KSWEEPANALYSIS(folders)   a cell array of folders
%
% For every folder (one contact stiffness) and every ROM:
%   gre_win      GRE over the first wave of impacts, 0 - t_win
%   t_track1     time the ROM stays within 1 % of the FOM (GRE(t), normalised
%                on the largest FOM norm, as in test_05_postProcessing)
%   imp_first    impulse error on the first impact [%]
%   imp_median   median impulse error over the impacts the ROM still tracks
%
% The impulse of an impact is the jump of the face velocity across it (mean
% normal displacement of the face, linear fits before and after): the saved
% force is sampled every 10 ns while an impact is a burst of micro-contacts a
% few ns long, so it cannot be integrated. Impacts are counted only while the
% ROM tracks the FOM (GRE(t) < 1 %), and grazing ones (velocity jump below
% 5 % of the largest) are left out. Same rules as test_05_sim5Impulse.
%
% Output: kSweep_summary.csv and kSweep_summary.{png,pdf} in
% results/Shock3D_kSweep.

here = fileparts(mfilename('fullpath'));
base = fullfile(here, 'results', 'Shock3D_kSweep');
if nargin < 1
    d = dir(fullfile(base, 'K*_h*'));
    d = d([d.isdir] & ~endsWith({d.name}, {'_step', '_smoke'}));
    folders = fullfile(base, {d.name});
end
t_win = 2e-6;
rows = {};
for i = 1:numel(folders)
    fo = folders{i};
    R  = load(fullfile(fo, 'run_config.mat'), 'cfg');
    kf = dir(fullfile(fo, 'FOMGA_*.mat'));
    if isempty(kf), fprintf('%s: no FOM yet, skipped\n', fo); continue; end
    F = load(fullfile(fo, kf(1).name), 't', 'y_contact', 'cpu_time');
    t = F.t(:)'; dt = t(2) - t(1);
    ev = impacts(F.y_contact, dt);
    Yf = stack(F.y_contact); nrm = max(sqrt(sum(Yf.^2, 1)));
    iw = t <= t_win;
    files = dir(fullfile(fo, 'ROM_*.mat'));
    for j = 1:numel(files)
        S = load(fullfile(fo, files(j).name), 'y_contact', 'n_modes', 'n_cc', 'cpu_time');
        Y = stack(S.y_contact);
        gw = 100 * norm(Yf(:, iw) - Y(:, iw), 'fro') / norm(Yf(:, iw), 'fro');
        gt = 100 * sqrt(sum((Yf - Y).^2, 1)) / nrm;
        k1 = find(gt > 1, 1); if isempty(k1), tt = t(end); else, tt = t(k1); end
        err = nan(1, numel(ev));
        for e = 1:numel(ev)
            if gt(min(ev(e).off + 5, numel(t))) >= 1, break; end
            dvr = jump(S.y_contact.(ev(e).face).normal, ev(e).on, ev(e).off, dt);
            err(e) = 100 * (dvr - ev(e).dv) / abs(ev(e).dv);
        end
        m = regexp(files(j).name, '^ROM_([A-Za-z]+)GA_', 'tokens', 'once');
        ncc = 0; if isfield(S, 'n_cc'), ncc = S.n_cc; end
        ok = ~isnan(err);
        rows(end+1, :) = {R.cfg.array_k_mult, string(m{1}), S.n_modes, ncc, gw, 1e6 * tt, ...
            err(1), median(abs(err(ok))), nnz(ok), numel(ev), S.cpu_time, F.cpu_time}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'k_mult', 'method', 'phi', 'n_cc', 'gre_win_pct', ...
    't_track1_us', 'imp_first_pct', 'imp_median_pct', 'n_tracked', 'n_impacts', 'cpu_s', 'cpu_fom_s'});
T = sortrows(T, {'k_mult', 'method', 'n_cc'});
writetable(T, fullfile(base, 'kSweep_summary.csv'));
fprintf('\n%-9s %-11s %5s | %9s %9s | %10s %10s %7s | %8s\n', 'k_mult', 'method', 'n_cc', ...
    'GRE 0-2', 'track 1%', 'imp first', 'imp median', 'tracked', 'cpu [s]');
for i = 1:height(T)
    fprintf('%-9g %-11s %5d | %8.3f%% %7.2f us | %+9.2f%% %9.2f%% %3d/%-3d | %8.0f\n', T.k_mult(i), ...
        T.method(i), T.n_cc(i), T.gre_win_pct(i), T.t_track1_us(i), T.imp_first_pct(i), ...
        T.imp_median_pct(i), T.n_tracked(i), T.n_impacts(i), T.cpu_s(i));
end
if numel(unique(T.k_mult)) >= 2, plot_sweep(T, base); end
end

% =====================================================================
function ev = impacts(yc, dt)
% Impacts of the FOM, per face; bursts closer than 30 ns are one impact.
    ev = struct('face', {}, 'on', {}, 'off', {}, 'dv', {});
    for f = fieldnames(yc)'
        a = any(yc.(f{1}).force > 0, 1);
        on = find(diff([0 a]) == 1); off = find(diff([a 0]) == -1);
        k = 1;
        while k < numel(on)
            if on(k+1) - off(k) <= 3, off(k) = off(k+1); on(k+1) = []; off(k+1) = [];
            else, k = k + 1; end
        end
        for k = 1:numel(on)
            ev(end+1) = struct('face', f{1}, 'on', on(k), 'off', off(k), ...
                'dv', jump(yc.(f{1}).normal, on(k), off(k), dt)); %#ok<AGROW>
        end
    end
    [~, o] = sort([ev.on]); ev = ev(o);
    ev = ev(abs([ev.dv]) >= 0.05 * max(abs([ev.dv])));
end
function dv = jump(Un, on, off, dt)
    w = 4; u = mean(Un, 1); n = numel(u);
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

function plot_sweep(T, base)
% Error against the contact stiffness, one line per model.
    k0 = min(T.k_mult);
    series = { "MT",         0,  'MT',                        [0.45 0.45 0.45], 's'
               "Rubin",      0,  'Rubin, full interface',     [0.106 0.686 0.478], 'o'
               "RubinIRG",   16, 'IR, $n_\mathrm{cc} = 16$',     [0.922 0.408 0.204], 'v'
               "RubinIRGSC", 16, 'IR+SC, $n_\mathrm{cc} = 16$',  [0.165 0.471 0.839], '^' };
    qty = { 'imp_median_pct', 'median impulse error [\%]', '(a) impulse error', true
            't_track1_us',    'time within 1 \% [$\mu$s]', '(b) tracking time', false };
    fs = 8;
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 7], 'Visible', 'off');
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for q = 1:2
        ax = nexttile(tl); hold(ax, 'on');
        for s = 1:size(series, 1)
            r = sortrows(T(T.method == series{s, 1} & T.n_cc == series{s, 2}, :), 'k_mult');
            if isempty(r), continue; end
            plot(ax, r.k_mult / k0, r.(qty{q, 1}), '-', 'Color', series{s, 4}, 'LineWidth', 1.2, ...
                'Marker', series{s, 5}, 'MarkerSize', 5, 'MarkerFaceColor', series{s, 4}, ...
                'DisplayName', series{s, 3});
        end
        set(ax, 'XScale', 'log', 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', ...
            'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.15);
        if qty{q, 4}, set(ax, 'YScale', 'log'); end
        xlabel(ax, '$k_c / k_c^\mathrm{Sim1}$', 'Interpreter', 'latex');
        ylabel(ax, qty{q, 2}, 'Interpreter', 'latex');
        title(ax, qty{q, 3}, 'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
        ax.TitleHorizontalAlignment = 'left';
        if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
        if q == 1
            lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs - 1, 'Box', 'off', ...
                'Orientation', 'horizontal', 'NumColumns', 4);
            lg.Layout.Tile = 'north';
        end
    end
    exportgraphics(fig, fullfile(base, 'kSweep_summary.png'), 'Resolution', 300);
    exportgraphics(fig, fullfile(base, 'kSweep_summary.pdf'), 'ContentType', 'vector');
    fprintf('Saved %s\n', fullfile(base, 'kSweep_summary.png'));
end
