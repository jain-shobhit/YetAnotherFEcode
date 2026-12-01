%% TEST_05_SIM1_FOMCHECK  Sim1 FOM at h = 0.125 ns over the whole campaign window
% =====================================================================
%  The step study verified the Sim1 FOM at 0.25 ns only over 0-4 us. In the
%  campaign every RM, whatever m, leaves the 0.25 ns FOM after 4-6 us, so
%  beyond that the reduction error cannot be told from the step error. This
%  run is the same FOM as the campaign (its run_config, 15 us, contact force
%  at every step) at 0.125 ns: compared with the 0.25 ns FOM it gives the
%  horizon over which the FOM itself is converged in h.
%
%  Result in results/THESIS/Campaign3D_Sim1_h025/h0125_fom (its own folder:
%  the 0.125 ns checks of block 4 are over 4 us and have their own config).
%
%     matlab -batch "run('test_05_sim1_fomCheck.m')"
%  check_smoke = true runs 20 ns into h0125_fom_smoke.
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
cfg.run = struct('FOM', 1, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
cfg.interface_reduction.enabled = 0;
run_dir = fullfile(camp_dir, 'h0125_fom');
if smoke
    cfg.tmax = 20e-9;
    run_dir = [run_dir '_smoke'];
    fprintf('*** SMOKE TEST: 20 ns ***\n');
end
fprintf('Sim1 FOM, h = %g ns, tmax = %g us, results: %s\n', 1e9 * cfg.h_int, 1e6 * cfg.tmax, run_dir);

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
contact = build_interfaces(Struct, cfg);
shock   = shock_forcing(Struct, cfg);

if ~isfolder(run_dir), mkdir(run_dir); end
save_run_config(run_dir, cfg, Struct, contact, shock);
fprintf('\n##### FOM h 0.125 ns (%s)\n', char(datetime('now', 'Format', 'dd/MM HH:mm')));
t0 = tic;
run_fom(Struct, contact, shock, cfg, run_dir);
fprintf('[check] FOM h 0.125 ns done in %.1f h\n', toc(t0) / 3600);
