%% =====================================================================
%  IMPACT ERRORS TABLE - 3D accelerometer, cases D, U (coarse) and F (fine)
%
%  camp3D_impact_table.tex   same format as val_2d_impact_tables.tex
%  (test_04_impactErrors): impulse I and duration D of the first and second
%  impact, relative to the reference, and impulse per node on the short window.
%
%  The proof mass hits the four stops of one side within a few tens of ns, so
%  the first two events of contact_impacts are two stops of the same hit. As
%  the 2D "first impact" is the free-flight arrival and the "second impact"
%  inherits the rebound, here an impact is a wave: consecutive events on the
%  stops of one side, closed by a change of side or by a pause over gap_wave.
%    I   total impulse of the wave, all stops of the side
%    D   median duration of the events of contact_impacts in the wave: the
%        span of the wave would grow with one late contact, even when each
%        contact gets shorter (the span is printed, not in the table)
%    e_I relative 2-norm of the difference of the per-node impulses over the
%        short window, all the contact nodes (in place of the 2D median
%        duration, which in D would run past the predictability horizon)
%  The ROM wave is the one on the same side whose start is closest.
%
%  Reference: FOM for D and U, RM m = 500 for F (no FOM on the fine mesh). The F
%  block has a step check instead of the RM row: RM-IR-SC n_L = 702 at 0.125
%  against 0.0625 ns. Also printed, not in the table: t_10 against the end of
%  the second wave.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
res = fullfile(test_root, 'results', 'THESIS');
fom = 'FOMGA_Q5_K0.003125.mat';
cases = struct( ...
    'tag',  {'D', 'U', 'F'}, ...
    'head', {'D, $10^6$ g, $m^* = 1000$, against the FOM', ...
             'U, $3\cdot10^5$ g, $m^* = 200$, against the FOM', ...
             'F, $10^6$ g, $m^* = 500$, against RM, $m = 500$'}, ...
    'dir',  {'Campaign3D_Sim1_h025', 'Campaign3D_Sim2_h025', 'CampaignFine_F1'}, ...
    'ref',  {fom, fom, 'ROM_RubinGA_Phi500_Q5_K0.000643.mat'}, ...
    'k',    {'0.003125', '0.003125', '0.000643'}, ...
    'm',    {1000, 200, 500}, ...
    'n_L',  {64, 64, [22 87]}, ...
    'T_s',  {2e-6, 6e-6, 3e-6}, ...
    'rm',   {true, true, false});
gap_merge = 100e-9;                 % micro-contacts of one event
gap_wave  = 500e-9;                 % pause closing a wave
tol_t = 0.10;
out_file = fullfile(test_root, 'figures', 'camp3D_impact_table.tex');

%% --- Errors -------------------------------------------------------------
fid = fopen(out_file, 'w');
fprintf(fid, '\\begin{table}[t]\n\\centering\n\\small\n');
fprintf(fid, ['\\caption{Impact errors of D, U and F [\\%%]: total impulse $I$ and median contact duration $D$ of the ' ...
    'first and second impact, and impulse per node $e_I$ on all the contact nodes over the first $2$, $6$ and $3\\,\\mu$s, ' ...
    'relative to the FOM for D and U and to RM with the full interface at $m = 500$ for F, where there is no FOM. An ' ...
    'impact is the sequence of contacts on the stops of one side, and $D$ is the median over those contacts. ' ...
    'Step check: RM-IR-SC, $n_L = 702$, at $0.125$ against $0.0625$~ns. ' ...
    '$n_L/n_b$ in parentheses.}\n\\label{tab:val_3d_impacts}\n']);
fprintf(fid, ['\\begin{tabular}{lrrrrr}\n\\hline\nROM & $I_1$ & $D_1$ & $I_2$ & $D_2$ & $e_I$ \\\\\n']);
for c = 1:numel(cases)
    C = cases(c);
    d = fullfile(res, C.dir);
    R0 = load(fullfile(d, C.ref), 't', 'y_contact', 'contact_force');
    t = R0.t(:)'; Y0 = stack_normal(R0.y_contact);
    cf0 = R0.contact_force;
    e0 = contact_impacts(cf0, gap_merge); w0 = waves(e0, gap_wave);
    n_b = size(cf0.F, 1);
    fprintf('\n=== %s: n_b %d, %d events, median D %.0f ns\n', C.tag, n_b, numel(e0), 1e9 * median([e0.duration]));
    for q = 1:numel(w0)
        fprintf('  wave %d %s %.3f-%.3f us, median D %.0f ns, I %.4g, %d events, last event I share %.1f %%\n', q, w0(q).side, ...
            1e6 * w0(q).t0, 1e6 * w0(q).t1, 1e9 * w0(q).D, w0(q).I, w0(q).n, 100 * w0(q).I_last / w0(q).I);
    end

    rows = {sprintf('MT, $m=%d$', C.m), sprintf('ROM_MTGA_Phi%d_Q5_K%s.mat', C.m, C.k)};
    if C.rm, rows(end+1, :) = {'RM, $m^*$', sprintf('ROM_RubinGA_Phi%d_Q5_K%s.mat', C.m, C.k)}; end %#ok<SAGROW>
    n_top = size(rows, 1);
    for n = C.n_L
        for v = {'IR', ''; 'IR-SC', 'SC'}'
            rows(end+1, :) = {sprintf('RM-%s, $n_L=%d$ (%.3f)', v{1}, n, n / n_b), ...
                sprintf('ROM_RubinIRG%sGA_Phi%d_CC%03d_Q5_K%s.mat', v{2}, C.m, n, C.k)}; %#ok<SAGROW>
        end
    end

    fprintf(fid, '\\hline\n\\multicolumn{6}{l}{%s} \\\\\n\\hline\n', C.head);
    fprintf('%-30s %6s %6s %6s %6s %6s | %6s %6s | %5s %5s | %s\n', 'ROM', 'I1', 'D1', 'I2', 'D2', 'e_I', ...
        'dt1 ns', 'dt2 ns', 't10', 'end2', 'span err 1, 2 [%], events in wave 1, 2 (ref)');
    for i = 1:size(rows, 1)
        L = load(fullfile(d, rows{i, 2}), 'y_contact', 'contact_force');
        e = contact_impacts(L.contact_force, gap_merge); w = waves(e, gap_wave);
        v = nan(1, 5); dts = nan(1, 2); sp = nan(1, 2); ne = nan(1, 2);
        for q = 1:2
            [r, dts(q)] = pair_wave(w0(q), w);
            if isempty(r), continue; end
            v(2 * q - 1) = rel(r.I, w0(q).I);
            v(2 * q)     = rel(r.D, w0(q).D);
            sp(q) = rel(r.t1 - r.t0, w0(q).t1 - w0(q).t0);
            ne(q) = r.n;
        end
        v(5) = impulse_err(cf0, L.contact_force, C.T_s);
        fprintf(fid, '%s & %s \\\\\n', rows{i, 1}, row_str(v));
        if i == n_top && i < size(rows, 1), fprintf(fid, '\\hline\n'); end

        Y = stack_normal(L.y_contact);
        err = sqrt(sum((Y0 - Y).^2, 1)) / max(sqrt(sum(Y0.^2, 1)));
        n10 = find(err > tol_t, 1); if isempty(n10), n10 = numel(t); end
        fprintf('%-30s %+6.1f %+6.1f %+6.1f %+6.1f %6.1f | %6.1f %6.1f | %5.2f %5.2f | %+6.1f %+6.1f, %d %d (%d %d)\n', ...
            regexprep(rows{i, 1}, '[\$\\{}]', ''), v, 1e9 * dts, 1e6 * t(n10), 1e6 * w0(2).t1, sp, ne, w0(1).n, w0(2).n);
    end

    if strcmp(C.tag, 'F')
        name = sprintf('ROM_RubinIRGSCGA_Phi%d_CC%03d_Q5_K%s.mat', C.m, 702, C.k);
        H1 = load(fullfile(d, 'h_check', 'h0125', name), 'contact_force');
        H2 = load(fullfile(d, 'h_check', 'h0625', name), 'contact_force');
        e1 = contact_impacts(H1.contact_force, gap_merge); w1 = waves(e1, gap_wave);
        e2 = contact_impacts(H2.contact_force, gap_merge); w2 = waves(e2, gap_wave);
        v = [rel(w1(1).I, w2(1).I), rel(w1(1).D, w2(1).D), rel(w1(2).I, w2(2).I), rel(w1(2).D, w2(2).D), ...
             impulse_err(H2.contact_force, H1.contact_force, C.T_s)];
        fprintf(fid, '\\hline\nStep check & %s \\\\\n', row_str(v));
        fprintf('%-30s %+6.2f %+6.2f %+6.2f %+6.2f %6.2f\n', 'Step check', v);
    end
end
fprintf(fid, '\\hline\n\\end{tabular}\n\\end{table}\n');
fclose(fid);
fprintf('\nSaved %s\n', out_file);

%% =====================================================================
function w = waves(e, gap)
% Groups the events, sorted by start, into impacts of one side.
    w = struct('side', {}, 't0', {}, 't1', {}, 'D', {}, 'durs', {}, 'I', {}, 'I_last', {}, 'n', {});
    for i = 1:numel(e)
        s = e(i).face(end-2:end);
        if isempty(w) || ~strcmp(w(end).side, s) || e(i).t_start - w(end).t1 > gap
            w(end+1) = struct('side', s, 't0', e(i).t_start, 't1', e(i).t_end, 'D', 0, 'durs', [], ...
                'I', 0, 'I_last', 0, 'n', 0); %#ok<AGROW>
        end
        k = numel(w);
        w(k).t1 = max(w(k).t1, e(i).t_end);
        w(k).durs(end+1) = e(i).duration;
        w(k).D  = median(w(k).durs);
        w(k).I  = w(k).I + e(i).impulse;
        w(k).I_last = e(i).impulse;
        w(k).n  = w(k).n + 1;
    end
end

function [r, dt] = pair_wave(w0, w)
    r = []; dt = NaN;
    c = find(strcmp({w.side}, w0.side));
    if isempty(c), return; end
    [~, m] = min(abs([w(c).t0] - w0.t0));
    r = w(c(m)); dt = r.t0 - w0.t0;
end

function v = rel(a, b)
    v = 100 * (a / b - 1);
end

function s = row_str(v)
% Table cells: I1, D1, I2, D2 signed, e_I (a norm) without the sign.
    c = arrayfun(@(x) cell_str(x, '+'), v(1:4), 'UniformOutput', false);
    s = strjoin([c, {cell_str(v(5), '')}], ' & ');
end

function s = cell_str(v, sgn)
% Same format as the 2D table: two digits above 10 %, one decimal below.
    if isnan(v), s = '--'; return; end
    if abs(v) >= 9.95
        s = sprintf(['%' sgn '.0f'], v);
    elseif abs(v) < 0.05
        s = '0.0';
    else
        s = sprintf(['%' sgn '.1f'], v);
    end
end

function Y = stack_normal(yc)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).normal]; %#ok<AGROW>
    end
end

function e = impulse_err(cfA, cfB, T)
    IA = node_impulse(cfA, T); IB = node_impulse(cfB, T);
    e = 100 * norm(IB - IA) / norm(IA);
end

function I = node_impulse(cf, T)
    t = cf.t(:)'; dt = t(2) - t(1);
    I = dt * full(sum(cf.F(:, t <= T + 1e-12), 2));
end
