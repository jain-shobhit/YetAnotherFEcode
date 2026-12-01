%% TEST_05_OFFLINE  Offline time of MT, RM, IR and IR-SC in one session
% =====================================================================
%  The offline_time saved with the runs cannot be compared across methods: each
%  run carries the load of its machine, and on the fine mesh RM (2503 s) comes
%  out above IR-SC (1852 s), which does all the work of RM and more. It also
%  mixes in steps that are not part of the method or leaves some out:
%    - MT includes the O(m^2) Gram-Schmidt of RomMC, which does not change the
%      subspace (distance 2e-15 at m = 1000 on the coarse mesh; it only rotates
%      pairs of nearly coincident modes). RM uses the same modes without it.
%    - RM, IR and IR-SC include the cond(Mr), cond(Kr) printed by RomRubin.
%    - IR and IR-SC do not include the Guyan pencil, computed outside the timer.
%
%  Here every method is timed in the same session, with neither of the first two
%  and with the Guyan pencil counted:
%    MT     eigs, sort, mass normalisation, reduced matrices, contact operator
%    RM     RomRubin.build, reduced matrices, contact operator
%    IR     RM + Guyan pencil + interface_reduction + contact operator
%    IR-SC  same as IR with the static correction, plus its compliance on the
%           contact constraints
%
%  Run it on the machine that produced the online times it goes with:
%     D, U   matlab -batch "offline_cases = {'D','U'}; run('test_05_offline.m')"
%     F      matlab -batch "offline_cases = {'F'}; run('test_05_offline.m')"
%
%  Writes results/THESIS/<campaign>/offline_times.mat for each case.
% =====================================================================
if ~exist('offline_cases', 'var'), offline_cases = {'D', 'U', 'F'}; end
clearvars -except offline_cases; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
if ~exist('KirchoffMaterial', 'class')
    run(fullfile(test_root, '..', '..', 'startup.m'));
end
cd(test_root);

all_cases = struct('tag', {'D', 'U', 'F'}, ...
    'dir', {'Campaign3D_Sim1_h025', 'Campaign3D_Sim2_h025', 'CampaignFine_F1'}, ...
    'm',   {1000, 200, 500}, ...
    'n_L', {64, 64, [22 87]}, ...
    'k',   {'0.003125', '0.003125', '0.000643'});

for c = all_cases(ismember({all_cases.tag}, offline_cases))
    d = fullfile(test_root, 'results', 'THESIS', c.dir);
    if ~isfile(fullfile(d, 'run_config.mat'))
        error('test_05_offline:NoConfig', ['%s not found. The script reads the ' ...
            'configuration of the campaign from results/THESIS/%s next to it.'], ...
            fullfile(d, 'run_config.mat'), c.dir);
    end
    C = load(fullfile(d, 'run_config.mat'), 'cfg');
    cfg = C.cfg;

    Struct = FeStructure();
    Struct.mesh_file    = cfg.mesh_file;
    Struct.element_type = cfg.element_type;
    Struct.E            = cfg.E;
    Struct.nu           = cfg.nu;
    Struct.rho          = cfg.rho;
    Struct.set_specs    = cfg.node_sets;
    Struct.bc_sets      = cfg.bc_sets;
    Struct.build();
    if isfield(cfg, 'local_contact_frames') && cfg.local_contact_frames
        Struct.set_contact_frames(cfg.interfaces);
    end
    Struct.compute_rayleigh_damping(cfg.array_QFactor(1), cfg.array_QFactor(2), cfg.Q_freq);
    contact = build_interfaces(Struct, cfg);

    % --- MT: same steps as RomMC.build and build_rom, without gram_schmidt ---
    t0 = tic;
    Mc = Struct.AssemblyObj.constrain_matrix(Struct.M);
    Kc = Struct.AssemblyObj.constrain_matrix(Struct.K);
    [Phi_c, D] = eigs(Kc, Mc, c.m, 'smallestabs');
    [~, sort_idx] = sort(diag(D));
    Phi_c = Phi_c(:, sort_idx);
    for i = 1:size(Phi_c, 2)
        Phi_c(:, i) = Phi_c(:, i) / sqrt(Phi_c(:, i)' * Mc * Phi_c(:, i));
    end
    P = Struct.AssemblyObj.unconstrain_vector(Phi_c);
    Pc = zeros(size(Phi_c));
    for ic = 1:size(Pc, 2)
        Pc(:, ic) = Struct.AssemblyObj.constrain_vector(P(:, ic));
    end
    Mr = P' * Struct.M * P;  Kr = P' * Struct.K * P;  Cr = P' * Struct.C * P;
    Mr = (Mr + Mr') / 2;     Kr = (Kr + Kr') / 2;     Cr = (Cr + Cr') / 2; %#ok<NASGU>
    N_run = reduced_contact_operator(contact.N, Pc, [], 0, []); %#ok<NASGU>
    t_mt = toc(t0);
    orth_err = max(abs(Mr - eye(c.m)), [], 'all');
    clear Mc Kc Phi_c D P Pc Mr Kr Cr

    % --- RM: the code used by the runs, without the conditioning printout -----
    t0 = tic;
    rom = RomRubin(Struct, c.m, contact.dofs);
    rom.reportConditioning = false;
    rom.build();
    [Mr, Kr, Cr] = rom.get_reduced_matrices();
    N_run = reduced_contact_operator(contact.N, rom.Pc, rom, 0, []); %#ok<NASGU>
    t_rm = toc(t0);

    % --- Guyan pencil, shared by all n_L --------------------------------------
    t0 = tic;
    [Kbb, Mbb] = guyan_interface_pencil(Struct, contact.dofs);
    t_guyan = toc(t0);

    % --- Interface reduction, same arguments as run_rom_sweep -----------------
    t_ir = nan(size(c.n_L));
    t_sc = nan(size(c.n_L));
    for j = 1:numel(c.n_L)
        t_ir(j) = ir_time(Mr, Kr, Cr, rom, contact, Kbb, Mbb, c.n_L(j), false);
        t_sc(j) = ir_time(Mr, Kr, Cr, rom, contact, Kbb, Mbb, c.n_L(j), true);
    end

    % --- Report ---------------------------------------------------------------
    host = strtrim(getenv('COMPUTERNAME'));
    fprintf('\n%s, m = %d, n_b = %d, on %s\n', c.tag, c.m, contact.n_bnd, host);
    fprintf('RESULT %-22s %10s %10s\n', 'model', 'now [s]', 'saved [s]');
    fprintf('RESULT %-22s %10.1f %10.1f\n', 'MT', t_mt, saved_offline(d, sprintf('ROM_MTGA_Phi%d_Q5_K%s.mat', c.m, c.k)));
    fprintf('RESULT %-22s %10.1f %10.1f\n', 'RM', t_rm, saved_offline(d, sprintf('ROM_RubinGA_Phi%d_Q5_K%s.mat', c.m, c.k)));
    for j = 1:numel(c.n_L)
        fprintf('RESULT %-22s %10.1f %10.1f\n', sprintf('IR, n_L = %d', c.n_L(j)), t_rm + t_guyan + t_ir(j), ...
            saved_offline(d, sprintf('ROM_RubinIRGGA_Phi%d_CC%03d_Q5_K%s.mat', c.m, c.n_L(j), c.k)));
        fprintf('RESULT %-22s %10.1f %10.1f\n', sprintf('IR-SC, n_L = %d', c.n_L(j)), t_rm + t_guyan + t_sc(j), ...
            saved_offline(d, sprintf('ROM_RubinIRGSCGA_Phi%d_CC%03d_Q5_K%s.mat', c.m, c.n_L(j), c.k)));
    end
    fprintf('RESULT Guyan pencil %.1f s | reduction alone, IR %s s, IR-SC %s s | max |P''*M*P - I| %.2e\n', ...
        t_guyan, mat2str(round(t_ir, 1)), mat2str(round(t_sc, 1)), orth_err);

    n_L = c.n_L; m = c.m;
    save(fullfile(d, 'offline_times.mat'), 't_mt', 't_rm', 't_guyan', 't_ir', 't_sc', 'n_L', 'm', 'orth_err', 'host');
    clear Struct contact rom Mr Kr Cr Kbb Mbb
end

%% =====================================================================
function t = ir_time(Mr, Kr, Cr, rom, contact, Kbb, Mbb, n_L, static_correction)
% Time of apply_interface_reduction in run_rom_sweep, 'global' mode, plus the
% contact operator and the compliance of the reduced model.
    t0 = tic;
    A = rom.Pc(contact.dofs, 1:rom.n_bnd);
    pencil = struct('K', A' * Kbb * A, 'M', A' * Mbb * A);
    [~, ~, ~, ~, info] = interface_reduction(Mr, Kr, Cr, rom.n_bnd, n_L, 'global', ...
        contact.blocks, pencil, static_correction, [], false);
    [~, ~] = reduced_contact_operator(contact.N, rom.Pc, rom, n_L, info);
    t = toc(t0);
end

function t = saved_offline(d, file)
% offline_time of the saved run, NaN when that file is not on this machine.
    t = NaN;
    if isfile(fullfile(d, file))
        S = load(fullfile(d, file), 'offline_time');
        t = S.offline_time;
    end
end
