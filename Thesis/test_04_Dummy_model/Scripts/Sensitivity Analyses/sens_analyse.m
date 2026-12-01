function T = sens_analyse(results_dir)
%SENS_ANALYSE Summary table of the 2D sensitivity campaign.
%
%   T = SENS_ANALYSE() reads results/Sens2D_V5/<case> for every case of
%   sens_case_table that has finished, writes summary.csv next to them and
%   returns the table. One row per case and model.
%
% Per case
%   horizon     first time the Rubin run and the same run with the shock
%               amplitude x (1 + 1e-9) differ by 1 %: how long a pointwise
%               comparison of ANY two models of this case can mean something
%   window W    min(100 us, horizon)
%   n_imp_fom   FOM impacts in the 100 us; max_pen_gap the largest
%               penetration of the FOM over the gap of its face (the wall
%               stays a hard stop if this is small)
% Per model (MT phi 200, Rubin phi 200, Rubin IR 16, Rubin IR+SC 16)
%   gre_W       GRE against the FOM over [0, W], contact DOFs of every face
%               (Frobenius norm over time)
%   t_track     first time GRE(t) exceeds 1 % (Inf: never within the 100 us);
%               t_track10 the same at 10 %
%   W2, W3, W4  end of the window holding the first 2 / 3 / 4 FOM impacts and the
%               rebound after them (onset of the next impact); gre_w2, gre_w3, gre_w4
%               are the GRE over [0, W2], [0, W3] and [0, W4]
%   dI_first    error of the impulse of the first impact, from the jump of
%               the face velocity across the impact (the sampled force is
%               aliased: impacts are bursts of ~2 ns), see impulse_jump
%   dI_med      median |impulse error| over the impacts before min(W, the
%               time the model's GRE(t) exceeds 10 %), n_dI of them
    if nargin < 1, results_dir = fullfile(fileparts(mfilename('fullpath')), 'results', 'Sens2D_V5'); end
    cases = sens_case_table();
    models = { 'MT',      'ROM_MTGA_Phi200_*.mat'
               'Rubin',   'ROM_RubinGA_Phi200_*.mat'
               'RubinIR', 'ROM_RubinIRGGA_Phi200_CC016_*.mat'
               'RubinSC', 'ROM_RubinIRGSCGA_Phi200_CC016_*.mat' };
    rows = {};
    for ic = 1:numel(cases)
        c = cases(ic);
        d = fullfile(results_dir, c.name);
        F = load_first(d, 'FOMGA_*.mat');
        R0 = load_first(d, 'ROM_RubinGA_Phi200_*.mat');
        P = load_first(fullfile(d, 'perturbed'), 'ROM_RubinGA_Phi200_*.mat');
        if isempty(F) || isempty(R0) || isempty(P) || ~isfile(fullfile(d, 'run_config.mat'))
            continue
        end
        C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
        n = min([numel(F.t), numel(R0.t), numel(P.t)]);
        t = 1e6 * F.t(1:n); t = t(:)';
        YF = stack_xy(F.y_contact); YF = YF(:, 1:n); nf = max(sqrt(sum(YF.^2, 1)));

        % horizon of this case
        gp = gre_t(stack_xy(R0.y_contact), stack_xy(P.y_contact), nf, n);
        i1 = find(gp > 1, 1);
        if isempty(i1), horizon = Inf; else, horizon = t(i1); end
        W = min(100, horizon);
        iw = t <= W;

        [ev, max_pen] = fom_events(F, C, t, n);
        Wn = [window_end(ev, t, n, 2, W), window_end(ev, t, n, 3, W), window_end(ev, t, n, 4, W)];

        for im = 1:size(models, 1)
            M = load_first(d, models{im, 2});
            if isempty(M), continue; end
            m = min(n, numel(M.t));
            g = gre_t(YF, stack_xy(M.y_contact), nf, m);
            gW = 100 * norm(YF(:, iw(1:m)) - stack_xy_sel(M.y_contact, iw(1:m)), 'fro') / norm(YF(:, iw(1:m)), 'fro');
            gN = zeros(1, 3);
            for iw2 = 1:3
                sel = t(1:m) <= Wn(iw2);
                gN(iw2) = 100 * norm(YF(:, sel) - stack_xy_sel(M.y_contact, sel), 'fro') / norm(YF(:, sel), 'fro');
            end
            it = find(g > 1, 1);  if isempty(it), tt = Inf; else, tt = t(it); end
            i10 = find(g > 10, 1); if isempty(i10), t10 = Inf; else, t10 = t(i10); end
            stop = min(W, t10);
            dI = [];
            for e = 1:numel(ev)
                if ev(e).t_on > stop, break; end
                [w1, w2] = impulse_windows(ev, e, F.t(1:n));
                if nnz(w1) < 3 || nnz(w2) < 3, continue; end
                dF = impulse_jump(F, ev(e).face, F.t(1:n), w1, w2);
                dM = impulse_jump(M, ev(e).face, F.t(1:n), w1, w2);
                if abs(dF) > 0, dI(end+1) = dM / dF - 1; end %#ok<AGROW>
            end
            if isempty(dI), dI1 = NaN; dIm = NaN; else, dI1 = dI(1); dIm = median(abs(dI)); end
            rows(end+1, :) = {c.name, c.k_mult, c.beta, c.impulse_g, models{im, 1}, horizon, W, ...
                numel(ev), max_pen, gW, tt, 100 * dI1, 100 * dIm, numel(dI), ...
                Wn(1), Wn(2), Wn(3), gN(1), gN(2), gN(3), t10}; %#ok<AGROW>
        end
    end
    T = cell2table(rows, 'VariableNames', {'case', 'k_mult', 'beta', 'A_g', 'model', 'horizon_us', ...
        'W_us', 'n_imp_fom', 'max_pen_over_gap', 'gre_W', 't_track_us', 'dI_first_pct', ...
        'dI_med_pct', 'n_dI', 'W2_us', 'W3_us', 'W4_us', 'gre_w2', 'gre_w3', 'gre_w4', 't_track10_us'});
    writetable(T, fullfile(results_dir, 'summary.csv'));
    fprintf('%d cases, %d rows written to %s\n', numel(unique(T.case)), height(T), fullfile(results_dir, 'summary.csv'));
end

% =====================================================================
function S = load_first(d, pattern)
    S = [];
    f = dir(fullfile(d, pattern));
    if isempty(f), return; end
    S = load(fullfile(f(1).folder, f(1).name), 't', 'y_contact');
end

function Y = stack_xy(yc)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).X; yc.(f{1}).Y]; %#ok<AGROW>
    end
end

function Y = stack_xy_sel(yc, sel)
    Y = stack_xy(yc); Y = Y(:, sel);
end

function g = gre_t(YA, YB, nf, n)
    g = 100 * sqrt(sum((YA(:, 1:n) - YB(:, 1:n)).^2, 1)) / nf;
end

function [ev, max_pen] = fom_events(F, C, t, n)
% Impacts of the FOM (t in us): any node past its wall, bursts merged within 2 samples.
    ev = struct('face', {}, 'i_on', {}, 'i_off', {}, 't_on', {});
    max_pen = 0;
    for f = fieldnames(C.Interfaces)'
        lbl = f{1};
        g = C.Interfaces.(lbl).gap_nodes(:);
        p = F.y_contact.(lbl).normal(:, 1:n) - g;
        max_pen = max(max_pen, max(p(:)) / g(1));
        idx = find(any(p > 0, 1));
        if isempty(idx), continue; end
        brk = [0, find(diff(idx) > 2), numel(idx)];
        for b = 1:numel(brk) - 1
            seg = idx(brk(b) + 1 : brk(b + 1));
            ev(end+1) = struct('face', lbl, 'i_on', seg(1), 'i_off', seg(end), 't_on', t(seg(1))); %#ok<AGROW>
        end
    end
    if ~isempty(ev), [~, o] = sort([ev.t_on]); ev = ev(o); end
end

function We = window_end(ev, t, n, k, W)
% End (us) of the window that holds the first k impacts of the FOM and the
% rebound that follows the k-th: the onset of the first later impact, or W.
    We = W;
    if numel(ev) < k, return; end
    t_end = max(t([ev(1:k).i_off]));
    nxt = find([ev.t_on] > t_end, 1);
    if ~isempty(nxt), We = min(W, ev(nxt).t_on); end
    We = min(We, t(n));
end

function [w1, w2] = impulse_windows(ev, e, t)
% Fit windows before and after impact e: 8 output samples long (0.4 us on the
% 50 ns grid), one sample away from the impact, clipped by the neighbouring
% impacts of the SAME face.
    dt = t(2) - t(1);
    t_on = t(ev(e).i_on); t_off = t(ev(e).i_off);
    gp = dt; a1 = t_on - 8*dt; b2 = t_off + 8*dt;
    same = find(strcmp({ev.face}, ev(e).face)); k = find(same == e);
    if k > 1, a1 = max(a1, t(ev(same(k - 1)).i_off) + gp); end
    if k < numel(same), b2 = min(b2, t(ev(same(k + 1)).i_on) - gp); end
    w1 = t >= a1 & t <= t_on - gp;
    w2 = t >= t_off + gp & t <= b2;
end

function dv = impulse_jump(S, lbl, t, w1, w2)
% Jump of the mean normal velocity of the face across the impact (I = m dv).
    u = mean(S.y_contact.(lbl).normal(:, 1:numel(t)), 1);
    p1 = polyfit(t(w1), u(w1), 1); p2 = polyfit(t(w2), u(w2), 1);
    dv = p2(1) - p1(1);
end
