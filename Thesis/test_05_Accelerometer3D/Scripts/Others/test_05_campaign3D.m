%% TEST_05_CAMPAIGN3D  Thesis campaign on Sim1 and Sim2 at h = 0.25 ns
% =====================================================================
%  The step study (test_05_sim1_stepStudy, test_05_sim1_stepCompare) found
%  the FOM and RM converged at h = 0.25 ns on Sim1 (0.03 % against 0.125 on
%  0-4 us, node impulses 0.05 %), MT limited by the reduction (7.8 % at any
%  h). CB needs 0.125 ns and is left out of the thesis. So everything here is
%  at 0.25 ns, with the contact force at every step (impulse metrics, SC
%  displacement correction):
%
%    Sim1  1e6 g along -z, 15 us
%    Sim2  3e5 g along +z, 15 us
%
%  The windows are limited by the FOM cost: no restart is possible
%  (the solver cannot resume from a saved gen-alpha state). The Sim1
%  FOM took 8.8 h (31511 s of integration, 1.01 Newton it/step): 0.415 s/step
%  over 0-4 us, as in the step study, and 0.565 s/step after, with the same
%  Newton count, so the step itself costs more once all stops are in contact.
%
%    block 1  FOM Sim1                                         (8.8 h, done)
%    block 2  FOM Sim2, 15 us as Sim1 (the 8 h limit is gone)  (~8.8 h)
%    block 3  MT and RM, full interface, m sweep               (~4.2 h)
%    block 4  RM-IR and RM-IR+SC at m*, n_cc = 16, 32, 64, 128 (2-16 per
%             face), and the checks at 0.125 ns: RM-IR and RM-IR+SC n_cc 16
%             on Sim1 over 4 us (against the StepStudy FOM at 0.125), RM m*
%             on Sim2 (the step was only verified at 1e6 g)
%  m* is chosen from the block 3 results and passed as camp_phi_star =
%  [m*_Sim1 m*_Sim2], as {list1, list2}, or as 'all' (every m of the sweep);
%  without it block 4 is skipped.
%
%  A run whose result file exists is skipped, so a block stopped by the
%  budget (or by hand) is resumed by launching it again. Before each run the
%  remaining budget is compared with its estimate times a margin (1.1 for
%  the FOM, whose cost per step is measured, 1.3 for the ROMs, rescaled from
%  the old parallel runs); a run that does not fit is left for the next
%  launch and the following ones are tried, so blocks can be combined and
%  the day is filled. One process, one run at a time, so that the online
%  times are comparable.
%
%     matlab -batch "camp_block = 1; run('test_05_campaign3D.m')"
%     matlab -batch "camp_block = [2 3]; run('test_05_campaign3D.m')"
%     matlab -batch "camp_block = [3 4]; camp_phi_star = [400 400]; run('test_05_campaign3D.m')"
%     matlab -batch "camp_block = [2 3 4]; camp_phi_star = 'all'; camp_budget_h = 80; run('test_05_campaign3D.m')"
%  camp_budget_h sets the budget (default 7.8 h); camp_smoke = true runs
%  20 ns of a small version of every block into THESIS/Campaign3D_smoke_*.
% =====================================================================
if ~exist('camp_block', 'var') || isempty(camp_block), camp_block = 1; end
if ~exist('camp_budget_h', 'var') || isempty(camp_budget_h), camp_budget_h = 7.8; end
if ~exist('camp_phi_star', 'var') || isempty(camp_phi_star), camp_phi_star = [NaN NaN]; end
if ~exist('camp_smoke', 'var') || isempty(camp_smoke), camp_smoke = false; end
blocks = camp_block; budget_s = 3600 * camp_budget_h; phi_star = camp_phi_star; smoke = camp_smoke;
clearvars -except blocks budget_s phi_star smoke; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
if ~exist('KirchoffMaterial', 'class')
    run(fullfile(test_root, '..', '..', 'startup.m'));
end
cd(test_root);
res = fullfile(test_root, 'results');

%% --- 1. Configurations ------------------------------------------------
% Sim1 from the same run_config as the step study, Sim2 from its GA_h05 run.
C1 = load(fullfile(res, 'Shock3D_Sim1', 'Shock3D_1000000g_2.0e-05s_2026-09-14_21-07', 'run_config.mat'));
C2 = load(fullfile(res, 'Shock3D_Sim2', 'GA_h05', 'run_config.mat'));
sims = struct('name', {'Sim1', 'Sim2'}, 'cfg', {C1.cfg, C2.cfg});
for s = 1:2
    c = sims(s).cfg;
    c.integrator          = 'genalpha';
    c.rho_inf             = 0.6;
    c.newton_tol          = 1e-6;
    c.dt                  = 1e-9;     % output grid = output_stride*dt = 10 ns
    c.output_stride       = 10;
    c.h_int               = 0.25e-9;
    c.contact_force_dt    = 0.25e-9;
    c.save_full_field     = true;
    c.save_rom_full_field = false;
    c.array_QFactor       = [5 200];
    c.Q_freq              = [7e3 5e7];
    c.array_k_mult        = 0.003125;
    c.test_name           = ['Campaign3D_' sims(s).name];
    sims(s).cfg = c;
end
T = [15 15] * 1e-6;
% Both sims share the structure, the eigenmodes and the interfaces: only the
% shock differs. Checked rather than assumed.
f_model = {'mesh_file', 'element_type', 'E', 'nu', 'rho', 'node_sets', 'bc_sets', 'interfaces'};
for f = f_model
    if isfield(sims(1).cfg, f{1}) && ~isequal(sims(1).cfg.(f{1}), sims(2).cfg.(f{1}))
        error('campaign3D:model', 'Sim1 and Sim2 differ in cfg.%s', f{1});
    end
end

% Same m for MT and RM, so that the curves share their points. On the old
% 0.5 ns runs RM reaches its plateau at m ~ 400 and drops again at 2000 on
% Sim1, and is converged from m ~ 600 on Sim2; MT stays at 5-8 % (Sim1)
% and 4 % (Sim2) whatever m.
cc_list = [16 32 64 128];
m_list  = {[100 200 400 1000 2000], [100 200 400 1000]};
T_check = 4e-6;     % Sim1 checks: the StepStudy FOM at 0.125 ns is 0-4 us
dirs = {fullfile(res, 'THESIS', 'Campaign3D_Sim1_h025'), fullfile(res, 'THESIS', 'Campaign3D_Sim2_h025')};
% camp_phi_star: [m1 m2], {list1, list2} or 'all' (every m of m_list); NaN
% or empty skips that sim in block 4
if ischar(phi_star) && strcmp(phi_star, 'all'), phi_star = m_list;
elseif ~iscell(phi_star), phi_star = num2cell(phi_star);
end
phi_star = cellfun(@(p) p(~isnan(p)), phi_star, 'UniformOutput', false);

if smoke
    T = [20 20] * 1e-9;
    T_check = 20e-9;
    cc_list = 16;
    m_list  = {100, 100};
    phi_star = {100, 100};
    dirs = strrep(dirs, 'Campaign3D_Sim', 'Campaign3D_smoke_Sim');
    fprintf('*** SMOKE TEST: 20 ns, m = 100 ***\n');
end

%% --- 2. Run list: one entry per call, with its estimate in minutes -------
% Estimates at 0.25 ns over 4 us of Sim1, from the sequential step study (FOM
% 0.415 s/step, RM m 1000 240 s, MT m 1000 128 s) and, for the other m, the
% old 0.5 ns runs rescaled by the same ratio; est_ir is a group of four n_cc.
% Each estimate is then scaled with the window, the part after 4 us by the
% ratio measured on the Sim1 FOM (0.565 / 0.415): untested on the ROMs, so
% taken as an upper bound.
est_rm = containers.Map([50 100 200 400 600 800 1000 1500 2000], num2cell([0.1 0.2 0.5 0.9 1.5 3 4 8.6 21.8]));
est_mt = containers.Map([50 100 200 400 600 1000 1500 2000 3000], num2cell([0.02 0.05 0.2 0.5 0.9 2.1 8.5 16.7 22.3]));
est_ir = containers.Map([100 200 400 600 800 1000 1500 2000], num2cell([0.3 0.5 2.1 3.8 8.3 12.6 27.8 80]));
r_late  = 0.565 / 0.415;
fom_min = @(t) (min(t, 4e-6) * 0.415 + max(t - 4e-6, 0) * 0.565) / 0.25e-9 / 60;
len = (min(T, 4e-6) + r_late * max(T - 4e-6, 0)) / 4e-6;

E = struct('sim', {}, 'kind', {}, 'model', {}, 'phi', {}, 'cc', {}, 'sc', {}, ...
           'h', {}, 'tmax', {}, 'est', {}, 'margin', {}, 'block', {});
for s = 1:2
    E(end+1) = entry(s, 'FOM', 'FOM', [], [], false, 0.25e-9, T(s), fom_min(T(s)), 1.1, s); %#ok<SAGROW>
end
for s = 1:2
    for p = m_list{s}
        E(end+1) = entry(s, 'ROM', 'Rubin', p, [], false, 0.25e-9, T(s), len(s) * est_rm(p), 1.3, 3); %#ok<SAGROW>
        E(end+1) = entry(s, 'ROM', 'MT', p, [], false, 0.25e-9, T(s), len(s) * est_mt(p), 1.3, 3); %#ok<SAGROW>
    end
end
% block 4, cheapest m first, so that a stop leaves the most m done
for p = unique([phi_star{:}])
    for s = 1:2
        if ~any(phi_star{s} == p), continue; end
        for sc = [false true]
            E(end+1) = entry(s, 'ROM', 'Rubin', p, cc_list, sc, 0.25e-9, T(s), ...
                len(s) * est_ir(p) * numel(cc_list) / 4, 1.3, 4); %#ok<SAGROW>
        end
    end
    if any(phi_star{1} == p)
        for sc = [false true]
            E(end+1) = entry(1, 'ROM', 'Rubin', p, cc_list(1), sc, 0.125e-9, T_check, ...
                2 * est_ir(p) / 4, 1.3, 4); %#ok<SAGROW>
        end
    end
    if any(phi_star{2} == p)
        E(end+1) = entry(2, 'ROM', 'Rubin', p, [], false, 0.125e-9, T(2), ...
            2 * len(2) * est_rm(p), 1.3, 4); %#ok<SAGROW>
    end
end
E = E(ismember([E.block], blocks));
no_phi = cellfun(@isempty, phi_star);
if any(blocks == 4) && any(no_phi)
    fprintf('block 4 without camp_phi_star for %s: those runs are skipped\n', ...
        strjoin({sims(no_phi).name}, ', '));
end
fprintf('block %s: %d runs, estimate %.1f h, budget %.1f h\n', mat2str(blocks), numel(E), ...
    sum([E.est]) / 60, budget_s / 3600);
if isempty(E), return; end

%% --- 3. Model ------------------------------------------------------------
t_all = tic;
cfg = sims(1).cfg;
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
% The FOM needs no modes: a FOM-only launch skips the eigenproblem.
n_eig = max([E.phi, 0]);
if n_eig > 0
    t_eig = tic;
    Struct.compute_eigenmodes(n_eig);
    fprintf('%d eigenmodes in %.0f s\n', n_eig, toc(t_eig));
end
contact = build_interfaces(Struct, cfg);

%% --- 4. Runs ---------------------------------------------------------------
n_done = 0; n_skip = 0; left = [];
for i = 1:numel(E)
    e = E(i);
    run_dir = dirs{e.sim};
    if e.h ~= 0.25e-9, run_dir = fullfile(run_dir, sprintf('h%04d_check', round(1e12 * e.h))); end
    todo = missing_cc(run_dir, e);
    if isempty(todo), n_skip = n_skip + 1; continue; end
    if toc(t_all) + 60 * e.margin * e.est > budget_s
        fprintf('\n[camp] %s does not fit (%.0f min x %.1f, %.1f h elapsed): left for the next launch\n', ...
            describe(e), e.est, e.margin, toc(t_all) / 3600);
        left(end+1) = i; %#ok<AGROW>
        continue
    end

    c = sims(e.sim).cfg;
    c.tmax = e.tmax;
    c.h_int = e.h;
    c.contact_force_dt = e.h;
    c.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
    c.run.(e.model) = 1;
    c.interface_reduction = struct('enabled', ~isempty(e.cc), 'mode', 'global', ...
        'equal_per_face', true, 'basis', 'guyan', 'static_correction', e.sc, ...
        'refine', false, 'skip_baseline', true);
    if ~isempty(e.cc), c.array_ccModes = todo; end
    if ~isempty(e.phi), c.array_linModes = e.phi; end
    % per run, since the output grid (shock.t_out) follows tmax
    sh = shock_forcing(Struct, c);
    if ~isfolder(run_dir), mkdir(run_dir); end
    if ~isfile(fullfile(run_dir, 'run_config.mat'))
        save_run_config(run_dir, c, Struct, contact, sh);
    end

    fprintf('\n##### [%d/%d] %s (%s, estimate %.0f min)\n', i, numel(E), describe(e), ...
        char(datetime('now', 'Format', 'HH:mm')), e.est);
    t0 = tic;
    if strcmp(e.kind, 'FOM')
        run_fom(Struct, contact, sh, c, run_dir);
    else
        run_rom_sweep(Struct, contact, sh, c, run_dir);
    end
    n_done = n_done + 1;
    fprintf('[camp] %s done in %.1f min (estimate %.0f)\n', describe(e), toc(t0) / 60, e.est);
end
fprintf('\n[camp] block %s: %d runs done, %d already there, %.1f h\n', mat2str(blocks), ...
    n_done, n_skip, toc(t_all) / 3600);
if ~isempty(left)
    fprintf('[camp] left for the next launch (%.1f h estimated):\n', sum([E(left).est]) / 60);
    for j = left, fprintf('         %s (%.0f min)\n', describe(E(j)), E(j).est); end
end

%% =====================================================================
function e = entry(sim, kind, model, phi, cc, sc, h, tmax, est, margin, block)
    e = struct('sim', sim, 'kind', kind, 'model', model, 'phi', phi, 'cc', cc, ...
               'sc', sc, 'h', h, 'tmax', tmax, 'est', est, 'margin', margin, 'block', block);
end

function s = describe(e)
    s = sprintf('Sim%d %s', e.sim, e.model);
    if ~isempty(e.cc), s = [s, ternary(e.sc, '-IR+SC', '-IR'), sprintf(' n_cc %s', mat2str(e.cc))]; end
    if ~isempty(e.phi), s = [s, sprintf(' m %d', e.phi)]; end
    s = [s, sprintf(' h %g ns, %g us', 1e9 * e.h, 1e6 * e.tmax)];
end

function todo = missing_cc(run_dir, e)
% The part of the entry whose result file is not there yet: [] if complete,
% 0 for a run without interface reduction, else the missing n_cc.
    if strcmp(e.kind, 'FOM')
        todo = ternary(isfile(fullfile(run_dir, 'FOMGA_Q5_K0.003125.mat')), [], 0);
        return
    end
    if isempty(e.cc)
        f = sprintf('ROM_%sGA_Phi%03d_Q5_K0.003125.mat', e.model, e.phi);
        todo = ternary(isfile(fullfile(run_dir, f)), [], 0);
        return
    end
    tag = [e.model 'IRG' ternary(e.sc, 'SC', '') 'GA'];
    todo = [];
    for n = e.cc
        f = sprintf('ROM_%s_Phi%03d_CC%03d_Q5_K0.003125.mat', tag, e.phi, n);
        if ~isfile(fullfile(run_dir, f)), todo(end+1) = n; end %#ok<AGROW>
    end
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
