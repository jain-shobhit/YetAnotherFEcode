%% =====================================================================
%  FORCE ANALYSIS - impacts per bumpstop, FOM against every ROM
%
%  Needs the contact force at every step (cfg.contact_force_dt = h_int, the
%  B15F campaign). For each folder and each model:
%
%    matched window (first t_win): every FOM impact is paired with the ROM
%       impact on the same face whose start is closest, within t_match. Error
%       on impulse, peak force and duration, relative to the FOM, averaged
%       over the pairs; "missed" FOM impacts and "extra" ROM ones counted.
%       Past the predictability horizon the trajectories are out of phase,
%       so a pointwise pairing would compare unrelated impacts.
%    whole run: number of impacts and total impulse delivered to the stops,
%       which are still meaningful once the trajectories have separated.
%
%  Writes force_impacts.csv in each folder and prints a summary.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

% V2 at 0 deg: ROMs at h = 0.125 ns against the FOM at 0.25 ns (test_04_rerunV2_00_h0125).
% V2 at 45 deg: IR and IR-SC at m* = 50 for CB and RM (test_04_rerunV2_45_m50).
folders = {'Campaign2D_B15F_V4_dir000', 'Campaign2D_B15F_V4_dir045', ...
           'Campaign2D_B15F_V5_dir000_h0125', 'Campaign2D_B15F_V5_dir045_m50'};
t_win     = 75e-6;      % matched window: the first quarter of the run
t_match   = 2e-6;       % largest start-time offset of a matched pair
gap_merge = 100e-9;     % micro-contacts closer than this belong to one impact

for k = 1:numel(folders)
    d = fullfile(test_root, 'results', 'THESIS', folders{k});
    F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'), 'contact_force');
    evF = contact_impacts(F.contact_force, gap_merge);
    inF = evF([evF.t_start] < t_win);

    files = dir(fullfile(d, 'ROM_*.mat'));
    rows = {};
    for j = 1:numel(files)
        tk = regexp(files(j).name, '^ROM_([A-Za-z]+?)GA_Phi(\d+)_', 'tokens', 'once');
        if isempty(tk), continue; end
        method = tk{1}; phi = str2double(tk{2});
        tc = regexp(files(j).name, '_CC(\d+)_', 'tokens', 'once');
        n_cc = 0; if ~isempty(tc), n_cc = str2double(tc{1}); end
        R = load(fullfile(d, files(j).name), 'contact_force');
        if ~isfield(R, 'contact_force') || isempty(R.contact_force), continue; end
        evR = contact_impacts(R.contact_force, gap_merge);

        % --- matched window ---
        eI = []; eP = []; eD = []; used = false(size(evR)); missed = 0;
        for e = 1:numel(inF)
            c = find(strcmp({evR.face}, inF(e).face) & ~used);
            if isempty(c), missed = missed + 1; continue; end
            [dtm, m] = min(abs([evR(c).t_start] - inF(e).t_start));
            if dtm > t_match, missed = missed + 1; continue; end
            m = c(m); used(m) = true;
            eI(end+1) = (evR(m).impulse  - inF(e).impulse)  / inF(e).impulse;  %#ok<SAGROW>
            eP(end+1) = (evR(m).peak     - inF(e).peak)     / inF(e).peak;     %#ok<SAGROW>
            eD(end+1) = (evR(m).duration - inF(e).duration) / inF(e).duration; %#ok<SAGROW>
        end
        extra = nnz(~used & [evR.t_start] < t_win);

        rows(end+1, :) = {method, phi, n_cc, numel(inF), numel(eI), missed, extra, ...
            100 * mean(abs(eI)), 100 * max(abs([eI 0])), 100 * mean(eI), ...
            100 * mean(abs(eP)), 100 * mean(abs(eD)), ...
            numel(evR), numel(evF), ...
            100 * (sum([evR.impulse]) - sum([evF.impulse])) / sum([evF.impulse])}; %#ok<SAGROW>
    end
    T = cell2table(rows, 'VariableNames', {'method', 'phi', 'n_cc', 'fom_impacts_win', ...
        'matched', 'missed', 'extra', 'impulse_err_mean_pct', 'impulse_err_max_pct', ...
        'impulse_bias_pct', 'peak_err_mean_pct', 'duration_err_mean_pct', ...
        'rom_impacts_run', 'fom_impacts_run', 'total_impulse_err_pct'});
    T = sortrows(T, {'method', 'phi', 'n_cc'});
    writetable(T, fullfile(d, 'force_impacts.csv'));

    fprintf('\n===== %s: FOM %d impacts in the first %.0f us, %d in the run =====\n', ...
        folders{k}, numel(inF), 1e6 * t_win, numel(evF));
    fprintf('%-11s %4s %4s | %5s %5s %5s | %9s %9s %9s | %8s %9s | %6s %9s\n', 'method', 'phi', 'ncc', ...
        'match', 'miss', 'extra', 'dI mean', 'dI max', 'dI bias', 'dPeak', 'dDur', 'n run', 'dI total');
    for r = 1:height(T)
        fprintf('%-11s %4d %4d | %5d %5d %5d | %8.2f%% %8.2f%% %+8.2f%% | %7.1f%% %8.1f%% | %6d %+8.2f%%\n', ...
            T.method{r}, T.phi(r), T.n_cc(r), T.matched(r), T.missed(r), T.extra(r), ...
            T.impulse_err_mean_pct(r), T.impulse_err_max_pct(r), T.impulse_bias_pct(r), ...
            T.peak_err_mean_pct(r), T.duration_err_mean_pct(r), T.rom_impacts_run(r), ...
            T.total_impulse_err_pct(r));
    end
end
