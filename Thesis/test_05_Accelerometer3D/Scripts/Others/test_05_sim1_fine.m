%% TEST_05_SIM1_FINE  Sim1 again at h = 0.5 ns: FOM and the convergence grid
% =====================================================================
%  Same model, shock and damping as Sim1 (1e6 g), integrated at half the
%  step so that the best ROMs - whose error at h = 1 ns is of the order of the
%  integration floor - can be quoted, and over the grid needed to show how
%  each family converges with the number of modes:
%
%     MT              phi = 200 ... 3000
%     Rubin           phi = 100 ... 2000
%     Rubin + IR + SC phi = 200 ... 2000, n_cc = 16 32 64 128
%
%  What changes with respect to Sim1, and why:
%     h_int    1 ns  -> 0.5 ns   the point of the exercise
%     tmax     20 us -> 8 us     at 1e6 g trajectories diverge after ~4-6 us,
%                                so the rest of the window cannot discriminate
%                                between models; 8 us leaves margin
%     output   20 ns -> 10 ns    Nyquist 50 MHz instead of 25, twice the
%                                samples per impact
%  Everything else is read from the Sim1 run_config, so the model is the same.
%
%  HOW TO RUN - two MATLAB sessions in parallel, same folder:
%     session 1:   sim1_part = 'FOM';  test_05_sim1_fine
%     session 2:   sim1_part = 'ROM';  test_05_sim1_fine
%  or sim1_part = 'all' to do everything in one session, FOM last.
%  sim1_smoke = true runs a 50 ns version of everything, to check the setup
%  in a couple of minutes before leaving it for the night.
%
%  Results go to results/Shock3D_Sim1/Fine_h05 (a fixed name, so that the two
%  sessions write to the same place). Then run test_05_postProcessing and
%  test_05_spectralAnalysis on that folder.
% =====================================================================
if ~exist('sim1_part', 'var') || isempty(sim1_part), sim1_part = 'all'; end
if ~exist('sim1_smoke', 'var') || isempty(sim1_smoke), sim1_smoke = false; end
part  = lower(sim1_part);
smoke = sim1_smoke;
clearvars -except part smoke; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
if ~exist('KirchoffMaterial', 'class')
    run(fullfile(test_root, '..', '..', 'startup.m'));
end
cd(test_root);

%% --- 1. Configuration: Sim1, then the changes -------------------------
% The Sim1 run_config is the single source for model, shock and damping. If
% this runs on another machine, copy that folder along (only run_config.mat
% is needed).
src_cfg = fullfile(test_root, 'results', 'Shock3D_Sim1', ...
    'Shock3D_1000000g_2.0e-05s_2026-09-14_21-07', 'run_config.mat');
if ~isfile(src_cfg)
    error('SIM1F:NoConfig', ['Sim1 run_config not found:\n  %s\nCopy that ' ...
        'folder here (only run_config.mat is needed).'], src_cfg);
end
C = load(src_cfg);  cfg = C.cfg;

cfg.integrator          = 'newmark';
cfg.newmark_alpha       = 0;
cfg.h_int               = 0.5e-9;
% Contact force saved by the solver (y_contact.(face).force/.pen and contact_force).
% [] = on the output grid; a multiple of h_int (e.g. cfg.h_int) resolves the
% impacts shorter than the output spacing. Sparse, so a few MB per run.
cfg.contact_force_dt = [];
cfg.dt                  = 1e-9;      % output grid = output_stride*dt = 10 ns
cfg.output_stride       = 10;
cfg.tmax                = 8e-6;
cfg.newton_tol          = 1e-6;
cfg.save_full_field     = true;
cfg.save_rom_full_field = true;
cfg.array_ccModes       = [16 32 64 128];
cfg.interface_reduction.mode = 'global';
cfg.interface_reduction.refine = false;

% {models, phi list, IR enabled, static correction}, cheapest first, so that
% an interrupted night still leaves the small end of every curve.
jobs = {{'Rubin'}, 100,                         0, 0; ...   % 200-2000 come as n_cc = 0 of the IR jobs
        {'MT'},    [200 600 1000],              0, 0; ...
        {'Rubin'}, [200 400 600 800 1000],      1, 1; ...
        {'MT'},    [1500 2000],                 0, 0; ...
        {'Rubin'}, [1500 2000],                 1, 1; ...   % n_cc = 0 is Rubin itself
        {'MT'},    3000,                        0, 0};

if smoke
    cfg.tmax = 50e-9;
    jobs = {{'Rubin'}, 100, 0, 0; {'MT'}, 200, 0, 0; {'Rubin'}, 200, 1, 1};
    cfg.array_ccModes = 16;
    fprintf('*** SMOKE TEST: 50 ns, three small models ***\n');
end

if smoke, run_dir = fullfile(test_root, 'results', 'Shock3D_Sim1', 'Fine_h05_smoke');
else,     run_dir = fullfile(test_root, 'results', 'Shock3D_Sim1', 'Fine_h05');
end
if ~isfolder(run_dir), mkdir(run_dir); end
cfg.test_name = 'Shock3D_Sim1_Fine_h05';
fprintf('Part: %s | results: %s\n', part, run_dir);
fprintf('h = %g ns, output every %g ns, tmax = %g us\n', ...
    cfg.h_int*1e9, cfg.output_stride*cfg.dt*1e9, cfg.tmax*1e6);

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

% Enough modes for every job of this part: Rubin and the damping printout
% read Struct.frequencies(max phi).
if any(strcmp(part, {'rom', 'all'}))
    n_eig = max(cellfun(@max, jobs(:, 2)));
else
    n_eig = 10;
end
t_eig = tic;
Struct.compute_eigenmodes(n_eig);
fprintf('%d eigenmodes in %.0f s\n', n_eig, toc(t_eig));

contact = build_interfaces(Struct, cfg);
shock   = shock_forcing(Struct, cfg);

cfg.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
save_run_config(run_dir, cfg, Struct, contact, shock);

%% --- 3. ROM grid ------------------------------------------------------
if any(strcmp(part, {'rom', 'all'}))
    for j = 1:size(jobs, 1)
        c = cfg;
        c.array_linModes = jobs{j, 2};
        c.interface_reduction.enabled = jobs{j, 3};
        c.interface_reduction.static_correction = logical(jobs{j, 4});
        for m = jobs{j, 1}, c.run.(m{1}) = 1; end
        fprintf('\n##### job %d/%d: %s phi %s IR %d SC %d (%s)\n', j, size(jobs, 1), ...
            strjoin(jobs{j, 1}, '+'), mat2str(jobs{j, 2}), jobs{j, 3}, jobs{j, 4}, ...
            char(datetime('now', 'Format', 'HH:mm')));
        run_rom_sweep(Struct, contact, shock, c, run_dir);
    end
    fprintf('\nROM GRID DONE (%s)\n', char(datetime('now', 'Format', 'HH:mm')));
end

%% --- 4. FOM -----------------------------------------------------------
if any(strcmp(part, {'fom', 'all'}))
    c = cfg;  c.run.FOM = 1;
    fprintf('\n##### FOM at h = %g ns (%s)\n', c.h_int*1e9, char(datetime('now', 'Format', 'HH:mm')));
    run_fom(Struct, contact, shock, c, run_dir);
    fprintf('\nFOM DONE (%s)\n', char(datetime('now', 'Format', 'HH:mm')));
end
