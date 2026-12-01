function T = sens_force_analyse(results_dir)
%SENS_FORCE_ANALYSE Impulse error e_I of the 2D sensitivity campaign (V5).
%
%   T = SENS_FORCE_ANALYSE() reads results/Sens2D_V5_force/<case> (test_04_sensForce:
%   force at every step, 25 us), writes summary_eI.csv next to them and returns
%   the table, one row per case and model.
%
%   e_I is the quantity of the validation chapter (test_04_impactErrors): relative
%   2-norm of the difference of the impulses per contact node between a ROM and
%   the FOM, from t = 0 to t_match = 2 us after the end of the second FOM impact,
%   in percent. n_win is the number of ROM impacts inside that window (2 when the
%   sequence of impacts is the same as the FOM's).
    if nargin < 1, results_dir = fullfile(fileparts(mfilename('fullpath')), 'results', 'Sens2D_V5_force'); end
    addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'Src'));
    t_match = 2e-6;
    cases = sens_case_table();
    cases = cases(~strcmp({cases.beta_tag}, 'b3D'));
    models = { 'MT',      'ROM_MTGA_Phi200_*.mat'
               'Rubin',   'ROM_RubinGA_Phi200_*.mat'
               'RubinIR', 'ROM_RubinIRGGA_Phi200_CC016_*.mat'
               'RubinSC', 'ROM_RubinIRGSCGA_Phi200_CC016_*.mat' };
    rows = {};
    for ic = 1:numel(cases)
        c = cases(ic);
        d = fullfile(results_dir, c.name);
        fF = dir(fullfile(d, 'FOMGA_*.mat'));
        if isempty(fF), continue; end
        F = load(fullfile(fF(1).folder, fF(1).name), 'contact_force');
        eF = contact_impacts(F.contact_force);
        if numel(eF) < 2
            warning('sens_force_analyse:FewImpacts', '%s: the FOM has %d impact(s) in 25 us, skipped.', c.name, numel(eF));
            continue
        end
        T_eI = eF(2).t_end + t_match;
        IF = node_impulse(F.contact_force, T_eI);
        for im = 1:size(models, 1)
            fM = dir(fullfile(d, models{im, 2}));
            if isempty(fM), continue; end
            R = load(fullfile(fM(1).folder, fM(1).name), 'contact_force');
            eR = contact_impacts(R.contact_force);
            eI = 100 * norm(node_impulse(R.contact_force, T_eI) - IF) / norm(IF);
            rows(end+1, :) = {c.name, c.k_mult, c.beta, c.impulse_g, models{im, 1}, ...
                1e6 * T_eI, eI, nnz([eR.t_start] < T_eI)}; %#ok<AGROW>
        end
    end
    T = cell2table(rows, 'VariableNames', {'case', 'k_mult', 'beta', 'A_g', 'model', 'T_eI_us', 'eI_pct', 'n_win'});
    writetable(T, fullfile(results_dir, 'summary_eI.csv'));
    fprintf('%d cases, %d rows written to %s\n', numel(unique(T.case)), height(T), fullfile(results_dir, 'summary_eI.csv'));
end

function I = node_impulse(cf, T)
    t = cf.t(:)'; dt = t(2) - t(1);
    I = dt * full(sum(cf.F(:, t <= T + 1e-12), 2));
end
