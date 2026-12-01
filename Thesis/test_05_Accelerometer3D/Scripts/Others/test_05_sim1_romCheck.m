%% TEST_05_SIM1_ROMCHECK  Sim1 ROMs at h = 0.125 ns over the whole campaign window
% =====================================================================
%  The Sim1 FOM at 0.125 ns (test_05_sim1_fomCheck) leaves the 0.25 ns FOM
%  after ~7 us (GRE 22 % over 0-15 us), and so does RM m 2000 at 0.25 ns,
%  growing at the same rate. Two readings: the dynamics amplifies any small
%  difference (chaotic sensitivity: the horizon is physical), or 0.25 ns is
%  too coarse beyond 4 us (step error: ROM and FOM at 0.125 would stay
%  together). These ROMs, same config as the campaign at 0.125 ns over
%  15 us, are compared with the 0.125 ns FOM in test_05_campaignSweep.
%
%  Result in results/THESIS/Campaign3D_Sim1_h025/h0125_rom15 (the h0125_check
%  folder holds the 4 us checks of block 4, with their own config).
%  A run whose result file exists is skipped. Cheapest run first.
%
%     matlab -batch "run('test_05_sim1_romCheck.m')"
%  check_smoke = true runs 20 ns into h0125_rom15_smoke.
% =====================================================================
if ~exist('check_smoke', 'var') || isempty(check_smoke), check_smoke = false; end
smoke = check_smoke;
clearvars -except smoke; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
if ~exist('KirchoffMaterial', 'class')
    run(fullfile(test_root, '..', '..', 'startup.m'));
end
cd(test_root);

camp_dir = fullfile(test_root, 'results', 'THESIS', 'Campaign3D_Sim1_h025');
C = load(fullfile(camp_dir, 'run_config.mat'));
cfg = C.cfg;
cfg.h_int            = 0.125e-9;
cfg.contact_force_dt = 0.125e-9;
run_dir = fullfile(camp_dir, 'h0125_rom15');
if smoke
    cfg.tmax = 20e-9;
    run_dir = [run_dir '_smoke'];
    fprintf('*** SMOKE TEST: 20 ns ***\n');
end

% {m, n_cc, sc}: n_cc empty for the full interface
runs = {1000, 64, true; 1000, [], false; 2000, [], false};
fprintf('Sim1 ROMs, h = %g ns, tmax = %g us, results: %s\n', 1e9 * cfg.h_int, 1e6 * cfg.tmax, run_dir);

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
t_eig = tic;
Struct.compute_eigenmodes(max([runs{:, 1}]));
fprintf('%d eigenmodes in %.0f s\n', max([runs{:, 1}]), toc(t_eig));
contact = build_interfaces(Struct, cfg);
shock   = shock_forcing(Struct, cfg);
if ~isfolder(run_dir), mkdir(run_dir); end

t_all = tic;
for i = 1:size(runs, 1)
    [m, n_cc, sc] = runs{i, :};
    if isempty(n_cc)
        f = sprintf('ROM_RubinGA_Phi%03d_Q5_K0.003125.mat', m);
        label = sprintf('RM m %d', m);
    else
        f = sprintf('ROM_RubinIRG%sGA_Phi%03d_CC%03d_Q5_K0.003125.mat', ternary(sc, 'SC', ''), m, n_cc);
        label = sprintf('RM-IR%s m %d n_cc %d', ternary(sc, '+SC', ''), m, n_cc);
    end
    if isfile(fullfile(run_dir, f)), fprintf('[check] %s already there\n', label); continue; end

    c = cfg;
    c.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 1, 'MCB', 0, 'MN', 0);
    c.interface_reduction = struct('enabled', ~isempty(n_cc), 'mode', 'global', ...
        'equal_per_face', true, 'basis', 'guyan', 'static_correction', sc, ...
        'refine', false, 'skip_baseline', true);
    if ~isempty(n_cc), c.array_ccModes = n_cc; end
    c.array_linModes = m;
    if ~isfile(fullfile(run_dir, 'run_config.mat'))
        save_run_config(run_dir, c, Struct, contact, shock);
    end

    fprintf('\n##### [%d/%d] %s h 0.125 ns (%s)\n', i, size(runs, 1), label, ...
        char(datetime('now', 'Format', 'dd/MM HH:mm')));
    t0 = tic;
    run_rom_sweep(Struct, contact, shock, c, run_dir);
    fprintf('[check] %s done in %.1f min\n', label, toc(t0) / 60);
end
fprintf('\n[check] all done in %.1f h\n', toc(t_all) / 3600);

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
