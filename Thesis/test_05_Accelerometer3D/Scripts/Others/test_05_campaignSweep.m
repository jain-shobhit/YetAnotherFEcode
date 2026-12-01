%% TEST_05_CAMPAIGNSWEEP  3D campaign: every ROM against the FOM, and the step checks
% =====================================================================
%  Reads results/THESIS/Campaign3D_Sim<s>_h025 (written by test_05_campaign3D)
%  and prints, for each sim:
%
%    1  full interface (block 3): MT and RM against the FOM at the same step
%       (0.25 ns). GRE on the windows 0-T_w (normal component of every
%       contact node, Frobenius norm over the window, as in
%       test_05_postProcessing), the 1 % tracking time t_1 (instantaneous
%       error normalised on the maximum of the reference over the run),
%       impulse per contact node over 0-T_w (relative 2-norm of the
%       difference) and total impulse over the run
%    2  interface reduction (block 4): RM-IR and RM-IR+SC for every m and
%       n_cc, against the FOM and against RM at the same m (the error the
%       interface reduction adds, free of the chaotic divergence of Sim1)
%    3  step checks at 0.125 ns (h0125_check): Sim1 IR and IR+SC n_cc 16
%       over 4 us, against themselves at 0.25 and against the StepStudy FOM
%       at 0.125; Sim2 RM over 15 us against itself at 0.25. The Sim1 FOM at
%       0.125 over 15 us (h0125_fom, test_05_sim1_fomCheck) against the
%       0.25 FOM, and the Sim1 ROMs at 0.125 over 15 us (h0125_rom15,
%       test_05_sim1_romCheck) against it, when there
% =====================================================================
clear; clc;

test_root = fileparts(mfilename('fullpath'));
camp_dir  = fullfile(test_root, 'results', 'THESIS');
step_fom  = fullfile(test_root, 'results', 'Shock3D_Sim1', 'StepStudy', 'h0125', 'FOMGA_Q5_K0.003125.mat');
sims      = {'Sim1', 'Sim2'};
models    = {'MT', 'Rubin'};
m_all     = [50 100 200 400 600 800 1000 1500 2000 3000];
cc_all    = [16 32 64 128];
T_w       = [1 2 4 8 15] * 1e-6;
tol_t     = 0.01;
fom_name  = 'FOMGA_Q5_K0.003125.mat';
rom_name  = @(model, m) sprintf('ROM_%sGA_Phi%03d_Q5_K0.003125.mat', model, m);
ir_name   = @(sc, m, n) sprintf('ROM_RubinIRG%sGA_Phi%03d_CC%03d_Q5_K0.003125.mat', ...
                                ternary(sc, 'SC', ''), m, n);

for s = 1:numel(sims)
    run_dir = fullfile(camp_dir, ['Campaign3D_' sims{s} '_h025']);
    chk_dir = fullfile(run_dir, 'h0125_check');
    if ~isfile(fullfile(run_dir, fom_name)), fprintf('\n%s: no FOM, skipped\n', sims{s}); continue; end
    F = load_run(fullfile(run_dir, fom_name));
    T_s = T_w(T_w <= F.t(end) + 1e-12);
    fprintf('\n=================== %s (FOM %.1f h) ===================\n', sims{s}, F.cpu / 3600);

    %% 1. Full interface
    fprintf('\n--- 1. full interface against the FOM: GRE [%%] and t_1 [us] ---\n');
    fprintf('%-6s %5s | %s | %8s | %8s\n', 'model', 'm', ...
        sprintf('0-%-5g us ', 1e6 * T_s), 't_1 [us]', 'cpu [s]');
    R = struct('model', {}, 'm', {}, 'run', {});
    for j = 1:numel(models)
        for m = m_all
            f = fullfile(run_dir, rom_name(models{j}, m));
            if ~isfile(f), continue; end
            B = load_run(f);
            R(end+1) = struct('model', models{j}, 'm', m, 'run', B); %#ok<SAGROW>
            fprintf('%-6s %5d | %s | %8.2f | %8.0f\n', models{j}, m, ...
                sprintf('%9.3g  ', gre_win(F, B, T_s)), t_track(F, B, tol_t), B.cpu);
        end
    end
    fprintf('\n--- 1. full interface: impulse per node [%%], total impulse 0-%g us [%%] ---\n', 1e6 * T_s(end));
    fprintf('%-6s %5s | %s | %8s\n', 'model', 'm', sprintf('0-%-5g us ', 1e6 * T_s), 'total');
    for k = 1:numel(R)
        if isempty(F.cf) || isempty(R(k).run.cf), continue; end
        [e, tot] = impulse_err(F.cf, R(k).run.cf, T_s);
        fprintf('%-6s %5d | %s | %+8.2f\n', R(k).model, R(k).m, sprintf('%9.3g  ', e), tot);
    end

    %% 2. Interface reduction
    fprintf('\n--- 2. RM-IR and RM-IR+SC [%%]: against the FOM | against RM at the same m ---\n');
    fprintf('%-7s %5s %4s | %7s %7s %6s %7s %7s %7s | %7s %7s | %6s\n', 'model', 'm', 'n_cc', ...
        'GRE 4', 'GRE 15', 't_1', 'I 4', 'I 15', 'I tot', 'GRE 15', 'I 15', 'cpu');
    for sc = [false true]
        for m = m_all
            k_rm = find(strcmp({R.model}, 'Rubin') & [R.m] == m, 1);
            for n = cc_all
                f = fullfile(run_dir, ir_name(sc, m, n));
                if ~isfile(f), continue; end
                B = load_run(f);
                g = gre_win(F, B, [4e-6 T_s(end)]);
                [ei, tot] = impulse_err(F.cf, B.cf, [4e-6 T_s(end)]);
                if isempty(k_rm), gr = NaN; er = [NaN NaN];
                else
                    gr = gre_win(R(k_rm).run, B, T_s(end));
                    er = impulse_err(R(k_rm).run.cf, B.cf, [4e-6 T_s(end)]);
                end
                fprintf('%-7s %5d %4d | %7.3g %7.3g %6.2f %7.3g %7.3g %+7.2f | %7.3g %7.3g | %6.0f\n', ...
                    ternary(sc, 'IR+SC', 'IR'), m, n, g, t_track(F, B, tol_t), ei, tot, gr, er(2), B.cpu);
            end
        end
    end

    %% 3. Step checks
    fprintf('\n--- 3. step checks at 0.125 ns [%%] ---\n');
    if s == 1
        S0 = [];
        if isfile(step_fom), S0 = load_run(step_fom); end
        fprintf('%-7s %5s %4s | %22s | %22s | %18s\n', 'model', 'm', 'n_cc', ...
            '0.125 vs 0.25: GRE 4, I 4', 'vs FOM 0.125: GRE 4, I 4', '0.25 vs FOM 0.25: GRE 4');
        for sc = [false true]
            for m = m_all
                f = fullfile(chk_dir, ir_name(sc, m, cc_all(1)));
                if ~isfile(f), continue; end
                C = load_run(f);
                B = load_run(fullfile(run_dir, ir_name(sc, m, cc_all(1))));
                e_self = impulse_err(B.cf, C.cf, 4e-6);
                if isempty(S0), g0 = NaN; e0 = NaN;
                else, g0 = gre_win(S0, C, 4e-6); e0 = impulse_err(S0.cf, C.cf, 4e-6);
                end
                fprintf('%-7s %5d %4d | %10.3g %10.3g  | %10.3g %10.3g  | %18.3g\n', ...
                    ternary(sc, 'IR+SC', 'IR'), m, cc_all(1), gre_win(B, C, 4e-6), e_self, ...
                    g0, e0, gre_win(F, B, 4e-6));
            end
        end
        f = fullfile(run_dir, 'h0125_fom', fom_name);
        if isfile(f)
            C = load_run(f);
            fprintf('\nFOM 0.125 against FOM 0.25 (%.1f h):\n', C.cpu / 3600);
            fprintf('  GRE   %s| t_1 %.2f us\n', sprintf('0-%g us %.3g  ', [1e6 * T_s; gre_win(C, F, T_s)]), ...
                t_track(C, F, tol_t));
            [e, tot] = impulse_err(C.cf, F.cf, T_s);
            fprintf('  I     %s| total %+.2f\n', sprintf('0-%g us %.3g  ', [1e6 * T_s; e]), tot);
            for m = m_all
                k_rm = find(strcmp({R.model}, 'Rubin') & [R.m] == m, 1);
                if isempty(k_rm), continue; end
                fprintf('  RM m %4d against FOM 0.125: GRE %s| t_1 %.2f us\n', m, ...
                    sprintf('0-%g us %.3g  ', [1e6 * T_s; gre_win(C, R(k_rm).run, T_s)]), ...
                    t_track(C, R(k_rm).run, tol_t));
            end
            % ROMs at 0.125 over 15 us (h0125_rom15, test_05_sim1_romCheck): if
            % they stay on the 0.125 FOM, the late divergence at 0.25 is step error
            r15 = fullfile(run_dir, 'h0125_rom15');
            l15 = [dir(fullfile(r15, 'ROM_RubinGA_*.mat')); dir(fullfile(r15, 'ROM_RubinIRG*.mat'))];
            if ~isempty(l15)
                fprintf('\nROMs at 0.125 against FOM 0.125 (same model at 0.25 against FOM 0.25 below):\n');
            end
            for k = 1:numel(l15)
                D = load_run(fullfile(r15, l15(k).name));
                B = load_run(fullfile(run_dir, l15(k).name));
                tag = regexprep(l15(k).name, '^ROM_|_Q5_K0\.003125\.mat$', '');
                fprintf('  %-26s GRE %s| t_1 %.2f us\n', tag, ...
                    sprintf('0-%g us %.3g  ', [1e6 * T_s; gre_win(C, D, T_s)]), t_track(C, D, tol_t));
                [e, tot] = impulse_err(C.cf, D.cf, T_s);
                fprintf('  %-26s I   %s| total %+.2f | cpu %.0f s\n', '', ...
                    sprintf('0-%g us %.3g  ', [1e6 * T_s; e]), tot, D.cpu);
                fprintf('  %-26s GRE %s| t_1 %.2f us (at 0.25)\n', '', ...
                    sprintf('0-%g us %.3g  ', [1e6 * T_s; gre_win(F, B, T_s)]), t_track(F, B, tol_t));
                fprintf('  %-26s GRE %s (0.125 against 0.25)\n', '', ...
                    sprintf('0-%g us %.3g  ', [1e6 * T_s; gre_win(B, D, T_s)]));
            end
        end
    else
        fprintf('%-7s %5s | %28s | %8s | %20s\n', 'model', 'm', '0.125 vs 0.25: GRE 4, 15, I 15', ...
            't_1 [us]', 'vs FOM: GRE 15 (0.25, 0.125)');
        for m = m_all
            f = fullfile(chk_dir, rom_name('Rubin', m));
            if ~isfile(f), continue; end
            C = load_run(f);
            B = load_run(fullfile(run_dir, rom_name('Rubin', m)));
            e = impulse_err(B.cf, C.cf, T_s(end));
            fprintf('%-7s %5d | %8.3g %8.3g %8.3g   | %8.2f | %9.3g %9.3g\n', 'Rubin', m, ...
                gre_win(B, C, [4e-6 T_s(end)]), e, t_track(B, C, tol_t), ...
                gre_win(F, B, T_s(end)), gre_win(F, C, T_s(end)));
        end
    end
end

%% =====================================================================
function r = load_run(p)
    L = load(p, 't', 'y_contact', 'contact_force', 'cpu_time');
    r.t   = L.t(:)';
    r.Y   = stack_normal(L.y_contact);
    r.cpu = L.cpu_time;
    r.cf  = [];
    if isfield(L, 'contact_force') && ~isempty(L.contact_force), r.cf = L.contact_force; end
end

function Y = stack_normal(yc)
    Y = [];
    for f = fieldnames(yc)'
        Y = [Y; yc.(f{1}).normal]; %#ok<AGROW>
    end
end

function g = gre_win(A, B, T_w)
    g = nan(size(T_w));
    for w = 1:numel(T_w)
        ka = A.t <= T_w(w) + 1e-12; kb = B.t <= T_w(w) + 1e-12;
        if nnz(ka) ~= nnz(kb), continue; end
        g(w) = 100 * norm(A.Y(:, ka) - B.Y(:, kb), 'fro') / norm(A.Y(:, ka), 'fro');
    end
end

function t1 = t_track(A, B, tol)
% First time at which ||B(t) - A(t)|| exceeds tol * max_t ||A(t)|| over the
% common part of the two runs.
    n = min(numel(A.t), numel(B.t));
    e = sqrt(sum((A.Y(:, 1:n) - B.Y(:, 1:n)).^2, 1)) / max(sqrt(sum(A.Y(:, 1:n).^2, 1)));
    k = find(e > tol, 1);
    if isempty(k), t1 = 1e6 * A.t(n); else, t1 = 1e6 * A.t(k); end
end

function [e, tot] = impulse_err(cfA, cfB, T_w)
    e = nan(size(T_w)); tot = NaN;
    if isempty(cfA) || isempty(cfB), return; end
    for w = 1:numel(T_w)
        IA = node_impulse(cfA, T_w(w)); IB = node_impulse(cfB, T_w(w));
        e(w) = 100 * norm(IB - IA) / norm(IA);
    end
    tot = 100 * (sum(IB) / sum(IA) - 1);
end

function I = node_impulse(cf, T)
    t = cf.t(:)'; dt = t(2) - t(1);
    I = dt * full(sum(cf.F(:, t <= T + 1e-12), 2));
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
