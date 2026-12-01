%% TEST_05_SIM1_STEPSTUDY  Sim1 at h = 0.5, 0.25 and 0.125 ns: which step?
% =====================================================================
%  Every Sim1 run so far is at h = 0.5 ns, never checked for gen-alpha on
%  this mesh. On the fine mesh 0.25 ns separated after 2.7 us and 0.125 was
%  needed; in 2D the FOM was converged at a step where the ROMs were not. So
%  the check is on the FOM and on the ROMs, each against itself and each ROM
%  against the FOM at the same step:
%
%     h = 0.5 ns     MT, CB, RM at m = 1000   (FOM copied from GA_h05)
%     h = 0.25 ns    MT, CB, RM at m = 1000, FOM
%     h = 0.125 ns   MT, CB, RM at m = 1000, FOM
%
%  Same model, shock and damping as Sim1 (read from its run_config), gen-alpha
%  rho_inf = 0.6 as in GA_h05, 4 us (the GA_h05 window: at 1e6 g the
%  trajectories separate after a few us), output every 10 ns, contact force at
%  every step (contact_force_dt = h_int) for the impulse metrics. One process,
%  one run at a time, so that the online times are comparable.
%
%  Results in results/Shock3D_Sim1/StepStudy/h<ps> (one folder per step: the
%  file names do not carry h). Then test_05_sim1_stepCompare.
%
%     matlab -batch "run('test_05_sim1_stepStudy.m')"
%  step_smoke = true runs 20 ns of everything at m = 100, to check the setup.
% =====================================================================
if ~exist('step_smoke', 'var') || isempty(step_smoke), step_smoke = false; end
smoke = step_smoke;
clearvars -except smoke; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
if ~exist('KirchoffMaterial', 'class')
    run(fullfile(test_root, '..', '..', 'startup.m'));
end
cd(test_root);

%% --- 1. Configuration: Sim1, then the changes -------------------------
src_cfg = fullfile(test_root, 'results', 'Shock3D_Sim1', ...
    'Shock3D_1000000g_2.0e-05s_2026-09-14_21-07', 'run_config.mat');
fom_h05 = fullfile(test_root, 'results', 'Shock3D_Sim1', 'GA_h05', 'FOMGA_Q5_K0.003125.mat');
C = load(src_cfg);  cfg = C.cfg;

cfg.integrator          = 'genalpha';
cfg.rho_inf             = 0.6;
cfg.newton_tol          = 1e-6;
cfg.dt                  = 1e-9;      % output grid = output_stride*dt = 10 ns
cfg.output_stride       = 10;
cfg.tmax                = 4e-6;
cfg.save_full_field     = true;
cfg.save_rom_full_field = false;
cfg.interface_reduction.enabled = 0;
cfg.test_name           = 'Shock3D_Sim1_StepStudy';

h_list  = [0.5 0.25 0.125] * 1e-9;
phi     = 1000;
methods = {'MT', 'CB', 'Rubin'};
if smoke
    cfg.tmax = 20e-9;
    h_list = [0.25 0.125] * 1e-9;
    phi = 100;
    fprintf('*** SMOKE TEST: 20 ns, m = 100 ***\n');
end
study_dir = fullfile(test_root, 'results', 'Shock3D_Sim1', ...
    ternary(smoke, 'StepStudy_smoke', 'StepStudy'));
fprintf('h = %s ns, m = %d, tmax = %g us, results: %s\n', ...
    mat2str(1e9 * h_list), phi, 1e6 * cfg.tmax, study_dir);

%% --- 2. Model ----------------------------------------------------------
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
Struct.compute_eigenmodes(phi);
fprintf('%d eigenmodes in %.0f s\n', phi, toc(t_eig));

contact = build_interfaces(Struct, cfg);
shock   = shock_forcing(Struct, cfg);

%% --- 3. Runs, coarsest step first ---------------------------------------
t_all = tic;
for h = h_list
    c = cfg;
    c.h_int = h;
    c.contact_force_dt = h;
    c.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
    run_dir = fullfile(study_dir, sprintf('h%04d', round(1e12 * h)));
    if ~isfolder(run_dir), mkdir(run_dir); end
    save_run_config(run_dir, c, Struct, contact, shock);

    c.array_linModes = phi;
    for m = methods
        c.run.(m{1}) = 1;
    end
    fprintf('\n##### h = %g ns: %s at m = %d (%s)\n', 1e9 * h, strjoin(methods, ', '), phi, ...
        char(datetime('now', 'Format', 'HH:mm')));
    t0 = tic;
    run_rom_sweep(Struct, contact, shock, c, run_dir);
    fprintf('[step] h = %g ns ROMs done in %.1f min\n', 1e9 * h, toc(t0) / 60);

    if h == 0.5e-9 && ~smoke
        % same model, step and output grid: only the contact force is missing
        copyfile(fom_h05, run_dir);
        fprintf('[step] h = 0.5 ns FOM copied from GA_h05 (no per-step force)\n');
        continue
    end
    c.run = struct('FOM', 1, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
    fprintf('\n##### h = %g ns: FOM (%s)\n', 1e9 * h, char(datetime('now', 'Format', 'HH:mm')));
    t0 = tic;
    run_fom(Struct, contact, shock, c, run_dir);
    fprintf('[step] h = %g ns FOM done in %.1f min\n', 1e9 * h, toc(t0) / 60);
end
fprintf('\n[step] complete in %.1f h\n', toc(t_all) / 3600);

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
