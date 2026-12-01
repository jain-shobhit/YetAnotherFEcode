%% =====================================================================
%  IMPACT ERRORS - first impact, second impact and median duration
%
%  Contact-force metrics that do not depend on the phase of the trajectory:
%    1st impact   up to the first contact the proof mass is in free flight,
%                 so every accurate model reaches the wall in the same state:
%                 the first impact is the same physical event for all of them
%                 and its error isolates the representation of the contact
%    2nd impact   inherits the error of the first rebound: measures how far it
%                 propagates. Paired with the ROM impact on the same face
%                 whose start is closest; the offset is reported and a pair
%                 farther than t_match is marked as missed
%    median D     median impact duration over the whole run, compared without
%                 pairing: with a linear penalty the duration is set by the
%                 stiffness seen at the contact, not by the incoming velocity
%    e_I          relative 2-norm of the difference of the impulses per node, all
%                 the contact nodes, from t = 0 to t_match after the end of the
%                 second FOM impact: the same two impacts, but where the force
%                 lands and not only how much of it. n_win is the number of ROM
%                 impacts inside that window (2 when the sequence is the same)
%  Impacts from the per-step contact force (contact_impacts, tau_m = 100 ns).
%
%  Writes impact_errors.csv in each folder and figures/val_2d_impacts.{pdf,png}
%  (duration error, rows: 1st impact, 2nd impact, median; columns: the four
%  configurations).
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

res_root = fullfile(test_root, 'results', 'THESIS');
% V2 at 0 deg: ROMs at h = 0.125 ns against the FOM at 0.25 ns (test_04_rerunV2_00_h0125).
% V2 at 45 deg: IR and IR-SC at m* = 50 for CB and RM (test_04_rerunV2_45_m50).
cfgs = struct( ...
    'folder', {'Campaign2D_B15F_V4_dir000', 'Campaign2D_B15F_V4_dir045', ...
               'Campaign2D_B15F_V5_dir000_h0125', 'Campaign2D_B15F_V5_dir045_m50'}, ...
    'name',   {'V1, $0^\circ$', 'V1, $45^\circ$', 'V2, $0^\circ$', 'V2, $45^\circ$'}, ...
    'n_b',    {26, 26, 212, 212});
t_match  = 2e-6;
m_mt_ref = 300;
out_dir  = fullfile(test_root, 'figures');
fs = 7.5;
col.MT = [0.165 0.471 0.839]; col.CB = [0.922 0.408 0.204]; col.Rubin = [0.106 0.686 0.478];
mk.CB = 's'; ms.CB = 5.5; mk.Rubin = 'o'; ms.Rubin = 4;
lbl.MT = 'MT'; lbl.CB = 'CB'; lbl.Rubin = 'RM';

%% --- Errors -------------------------------------------------------------
E = cell(numel(cfgs), 1);
for k = 1:numel(cfgs)
    d = fullfile(res_root, cfgs(k).folder);
    F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'), 'contact_force');
    eF = contact_impacts(F.contact_force);
    medF = median([eF.duration]);
    T_eI = eF(2).t_end + t_match;
    IF = node_impulse(F.contact_force, T_eI);
    files = dir(fullfile(d, 'ROM_*.mat'));
    rows = {};
    for j = 1:numel(files)
        tk = regexp(files(j).name, '^ROM_([A-Za-z]+?)GA_Phi(\d+)_', 'tokens', 'once');
        if isempty(tk), continue; end
        tc = regexp(files(j).name, '_CC(\d+)_', 'tokens', 'once');
        n_cc = 0; if ~isempty(tc), n_cc = str2double(tc{1}); end
        R = load(fullfile(d, files(j).name), 'contact_force');
        eR = contact_impacts(R.contact_force);
        row = {tk{1}, str2double(tk{2}), n_cc};
        for q = 1:2
            [r, dt] = pair(eF(q), eR, t_match);
            if isempty(r)
                row = [row, {NaN, NaN, NaN, NaN, false}]; %#ok<AGROW>
            else
                row = [row, {rel(r.impulse, eF(q).impulse), rel(r.duration, eF(q).duration), ...
                             rel(r.peak, eF(q).peak), 1e6 * dt, true}]; %#ok<AGROW>
            end
        end
        row = [row, {rel(median([eR.duration]), medF), numel(eR), ...
            100 * norm(node_impulse(R.contact_force, T_eI) - IF) / norm(IF), nnz([eR.t_start] < T_eI)}]; %#ok<AGROW>
        rows(end+1, :) = row; %#ok<SAGROW>
    end
    T = cell2table(rows, 'VariableNames', {'method', 'phi', 'n_cc', ...
        'I1_pct', 'D1_pct', 'P1_pct', 'dt1_us', 'paired1', ...
        'I2_pct', 'D2_pct', 'P2_pct', 'dt2_us', 'paired2', 'Dmed_pct', 'n_impacts', 'eI_pct', 'n_win'});
    T = sortrows(T, {'method', 'phi', 'n_cc'});
    writetable(T, fullfile(d, 'impact_errors.csv'));
    E{k} = T;
    fprintf('\n%s: FOM 1st impact %s at %.2f us (D %.0f ns, %d nodes), 2nd %s at %.2f us (D %.0f ns), %d impacts, median D %.0f ns\n', ...
        cfgs(k).folder, eF(1).face, 1e6 * eF(1).t_start, 1e9 * eF(1).duration, eF(1).max_nodes, ...
        eF(2).face, 1e6 * eF(2).t_start, 1e9 * eF(2).duration, numel(eF), 1e9 * medF);
    unp = T(~T.paired2, :);
    for r = 1:height(unp)
        fprintf('   2nd impact NOT paired: %s m %d n_L %d\n', unp.method{r}, unp.phi(r), unp.n_cc(r));
    end
    fprintf('   largest 2nd-impact offset among paired: %.2f us\n', max(abs(T.dt2_us(T.paired2))));
    fprintf('   e_I window: %.2f us\n', 1e6 * T_eI);
    other = T(T.n_win ~= 2, :);
    for r = 1:height(other)
        fprintf('   %d impacts in the e_I window: %s m %d n_L %d\n', other.n_win(r), other.method{r}, other.phi(r), other.n_cc(r));
    end
end
save(fullfile(out_dir, 'val_2d_impacts_data.mat'), 'E', 'cfgs');

%% --- Figure: duration error, 3 x 4 -------------------------------------
qs = {'D1_pct', '1st impact'; 'D2_pct', '2nd impact'; 'Dmed_pct', 'median, all impacts'};
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17 14]);
tl = tiledlayout(fig, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for iq = 1:size(qs, 1)
    for k = 1:numel(cfgs)
        ax = nexttile(tl); hold(ax, 'on');
        T = E{k};
        mt = T(strcmp(T.method, 'MT') & T.phi == m_mt_ref, :);
        yline(ax, clip(mt.(qs{iq, 1})), '-.', 'Color', col.MT, 'LineWidth', 1.0, 'HandleVisibility', 'off');
        for m = {'CB', 'Rubin'}
            sc = T(strcmp(T.method, [m{1} 'IRGSC']), :);
            phi = sc.phi(1);
            base = T(strcmp(T.method, m{1}) & T.phi == phi, :);
            yline(ax, clip(base.(qs{iq, 1})), ':', 'Color', col.(m{1}), 'LineWidth', 1.0, 'HandleVisibility', 'off');
            for v = {'IRG', '-', col.(m{1}), sprintf('%s-IR', lbl.(m{1})); ...
                     'IRGSC', '--', 'w', sprintf('%s-IR-SC', lbl.(m{1}))}'
                r = T(strcmp(T.method, [m{1} v{1}]) & T.phi == phi, :);
                r = sortrows(r, 'n_cc');
                plot(ax, r.n_cc / cfgs(k).n_b, clip(r.(qs{iq, 1})), v{2}, 'Color', col.(m{1}), ...
                    'LineWidth', 1.1, 'Marker', mk.(m{1}), 'MarkerSize', ms.(m{1}), ...
                    'MarkerFaceColor', v{3}, 'DisplayName', v{4});
            end
        end
        cc = unique(T.n_cc(T.n_cc > 0)); x = cc / cfgs(k).n_b;
        set(ax, 'XScale', 'log', 'YScale', 'log', 'XTick', x, 'XMinorTick', 'off', 'XMinorGrid', 'off', ...
            'XTickLabel', arrayfun(@(v) sprintf('%.2f', v), x, 'UniformOutput', false), ...
            'YTick', 10.^(-2:1:2));
        xlim(ax, [x(1) / 1.3, x(end) * 1.3]); ylim(ax, [1e-2 1e2]);
        if iq == 1
            title(ax, cfgs(k).name, 'Interpreter', 'latex', 'FontSize', fs + 0.5, 'FontWeight', 'normal');
        end
        if k == 1
            ylabel(ax, {['\textbf{' qs{iq, 2} '}'], '$|\Delta D| / D_{\mathrm{FOM}}$ [\%]'}, 'Interpreter', 'latex');
        end
        if iq == size(qs, 1), xlabel(ax, '$n_L / n_b$', 'Interpreter', 'latex'); end
        set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
            'LineWidth', 0.5, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
        if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
        if iq == 1 && k == 1
            plot(ax, NaN, NaN, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0, 'DisplayName', 'full interface ($m^*$)');
            plot(ax, NaN, NaN, '-.', 'Color', col.MT, 'LineWidth', 1.0, 'DisplayName', sprintf('MT, $m = %d$', m_mt_ref));
            lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs + 0.5, 'Orientation', 'horizontal', ...
                'Box', 'off', 'NumColumns', 6);
            lg.Layout.Tile = 'north';
        end
    end
end
exportgraphics(fig, fullfile(out_dir, 'val_2d_impacts.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, 'val_2d_impacts.png'), 'Resolution', 300);
fprintf('\nSaved figures/val_2d_impacts.{pdf,png}\n');

%% =====================================================================
function [r, dt] = pair(e, eR, t_match)
    r = []; dt = NaN;
    c = find(strcmp({eR.face}, e.face));
    if isempty(c), return; end
    [dt, m] = min(abs([eR(c).t_start] - e.t_start));
    if dt > t_match, r = []; return; end
    r = eR(c(m)); dt = r.t_start - e.t_start;
end

function v = rel(a, b)
    v = 100 * (a / b - 1);
end

function I = node_impulse(cf, T)
    t = cf.t(:)'; dt = t(2) - t(1);
    I = dt * full(sum(cf.F(:, t <= T + 1e-12), 2));
end

function y = clip(v)
% Absolute value on a log axis; a missed impact (NaN) is drawn at the top.
    y = abs(v); y(isnan(y)) = 100; y = max(y, 1e-2);
end
