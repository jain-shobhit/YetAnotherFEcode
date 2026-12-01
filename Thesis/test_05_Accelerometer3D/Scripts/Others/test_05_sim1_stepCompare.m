%% TEST_05_SIM1_STEPCOMPARE  Step study of Sim1: convergence in h
% =====================================================================
%  Reads results/Shock3D_Sim1/StepStudy/h0500, h0250, h0125 (written by
%  test_05_sim1_stepStudy) and prints three tables:
%
%    1  self-convergence: every model at h = 0.5 and 0.25 ns against the same
%       model at 0.125 ns. GRE on the windows 0-T_w and the time t_1 at which
%       the instantaneous error first exceeds 1 % (normalised on the maximum
%       of the reference over the run, as the 2D tracking time)
%    2  reduction error: every ROM against the FOM at the same step. If it
%       changes with h, the ROM error at the coarse step is not a reduction
%       error
%    3  contact force: impulse per contact node over 0-T_w (relative 2-norm of
%       the difference) and total impulse, against the same model at 0.125 ns
%       and each ROM against the FOM at the same step. The FOM at 0.5 ns was
%       saved without per-step force and is skipped
%
%  GRE as in test_05_postProcessing: normal component of every contact node,
%  Frobenius norm over the window.
% =====================================================================
clear; clc;

test_root = fileparts(mfilename('fullpath'));
study_dir = fullfile(test_root, 'results', 'Shock3D_Sim1', 'StepStudy');
h_tag  = {'h0500', 'h0250', 'h0125'};
h_val  = [0.5 0.25 0.125];
models = {'FOM', 'MT', 'CB', 'Rubin'};
phi    = 1000;
T_w    = [1 2 3 4] * 1e-6;
tol_t  = 0.01;

%% --- Load ---------------------------------------------------------------
R = struct();
for i = 1:numel(h_tag)
    for j = 1:numel(models)
        if strcmp(models{j}, 'FOM'), f = 'FOMGA_Q5_K0.003125.mat';
        else, f = sprintf('ROM_%sGA_Phi%03d_Q5_K0.003125.mat', models{j}, phi);
        end
        p = fullfile(study_dir, h_tag{i}, f);
        if ~isfile(p), R(i, j).ok = false; continue; end
        L = load(p, 't', 'y_contact', 'contact_force', 'cpu_time');
        R(i, j).ok = true;
        R(i, j).t  = L.t(:)';
        R(i, j).Y  = stack_normal(L.y_contact);
        R(i, j).cpu = L.cpu_time;
        if isfield(L, 'contact_force') && ~isempty(L.contact_force) && ...
                abs(diff(L.contact_force.t(1:2)) - 1e-9 * h_val(i)) < 1e-15
            R(i, j).cf = L.contact_force;
        else
            R(i, j).cf = [];
        end
    end
end

%% --- 1. Self-convergence --------------------------------------------------
fprintf('\n=== 1. Each model against itself at h = 0.125 ns ===\n');
fprintf('%-6s %6s | %s | %8s | %8s\n', 'model', 'h [ns]', ...
    sprintf('GRE 0-%g us  ', 1e6 * T_w), 't_1 [us]', 'cpu [s]');
for j = 1:numel(models)
    ref = R(3, j);
    for i = 1:2
        if ~R(i, j).ok || ~ref.ok, continue; end
        fprintf('%-6s %6.3f | %s | %8.2f | %8.0f\n', models{j}, h_val(i), ...
            sprintf('%10.3g    ', gre_win(ref, R(i, j), T_w)), t_track(ref, R(i, j), tol_t), R(i, j).cpu);
    end
    if ref.ok, fprintf('%-6s %6.3f | %s | %8s | %8.0f\n', models{j}, 0.125, repmat(' ', 1, 14 * numel(T_w)), '', ref.cpu); end
end

%% --- 2. Reduction error at each step ----------------------------------------
fprintf('\n=== 2. Each ROM against the FOM at the same step ===\n');
fprintf('%-6s %6s | %s | %8s\n', 'model', 'h [ns]', sprintf('GRE 0-%g us  ', 1e6 * T_w), 't_1 [us]');
for j = 2:numel(models)
    for i = 1:3
        if ~R(i, j).ok || ~R(i, 1).ok, continue; end
        fprintf('%-6s %6.3f | %s | %8.2f\n', models{j}, h_val(i), ...
            sprintf('%10.3g    ', gre_win(R(i, 1), R(i, j), T_w)), t_track(R(i, 1), R(i, j), tol_t));
    end
end

%% --- 3. Contact force ---------------------------------------------------------
fprintf('\n=== 3. Impulse per contact node over 0-T_w: relative 2-norm of the difference [%%] ===\n');
fprintf('%-24s | %s | %s\n', 'pair', sprintf('0-%g us   ', 1e6 * T_w), 'total impulse 0-4 us [%]');
for j = 1:numel(models)
    for i = 1:2
        if R(i, j).ok && R(3, j).ok && ~isempty(R(i, j).cf) && ~isempty(R(3, j).cf)
            print_force(sprintf('%s %.3g vs 0.125', models{j}, h_val(i)), R(3, j).cf, R(i, j).cf, T_w);
        end
    end
end
for j = 2:numel(models)
    for i = 1:3
        if R(i, j).ok && R(i, 1).ok && ~isempty(R(i, j).cf) && ~isempty(R(i, 1).cf)
            print_force(sprintf('%s vs FOM at %.3g', models{j}, h_val(i)), R(i, 1).cf, R(i, j).cf, T_w);
        end
    end
end

%% =====================================================================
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
        g(w) = 100 * norm(A.Y(:, ka) - B.Y(:, kb), 'fro') / norm(A.Y(:, ka), 'fro');
    end
end

function t1 = t_track(A, B, tol)
% First time at which ||B(t) - A(t)|| exceeds tol * max_t ||A(t)||.
    n = min(numel(A.t), numel(B.t));
    e = sqrt(sum((A.Y(:, 1:n) - B.Y(:, 1:n)).^2, 1)) / max(sqrt(sum(A.Y.^2, 1)));
    k = find(e > tol, 1);
    if isempty(k), t1 = 1e6 * A.t(n); else, t1 = 1e6 * A.t(k); end
end

function print_force(name, cfA, cfB, T_w)
    e = nan(size(T_w));
    for w = 1:numel(T_w)
        IA = node_impulse(cfA, T_w(w)); IB = node_impulse(cfB, T_w(w));
        e(w) = 100 * norm(IB - IA) / norm(IA);
    end
    IA = node_impulse(cfA, T_w(end)); IB = node_impulse(cfB, T_w(end));
    fprintf('%-24s | %s | %+8.2f\n', name, sprintf('%8.3g   ', e), 100 * (sum(IB) / sum(IA) - 1));
end

function I = node_impulse(cf, T)
    t = cf.t(:)'; dt = t(2) - t(1);
    I = dt * full(sum(cf.F(:, t <= T + 1e-12), 2));
end
