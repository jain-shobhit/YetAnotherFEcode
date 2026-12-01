%% TEST_05_KSWEEP  Contact stiffness sweep on the coarse 3D mesh
% =====================================================================
%  Same model, shock and damping as Sim1 GA_h05 (coarse mesh, 1e6 g, 4 us,
%  generalized-alpha rho_inf 0.6), with the contact penalty multiplied by
%  ksweep_mult. The point: modal truncation lacks the local flexibility of the
%  structure at the contact, and that matters only when the contact spring is
%  stiffer than the structure there. At the Sim1 value (k_c = 5e6 N/m per
%  node) the contact is soft; x100 gives 5e8 N/m, the value of the previous
%  thesis.
%
%  Input variables (set before calling, all optional):
%     ksweep_mult    multiplier on the Sim1 k_mult (default 10)
%     ksweep_h       integration step [s] (default 0.5e-9, the Sim1 value)
%     ksweep_part    'fom' | 'rom' | 'all' (default 'all', FOM last)
%     ksweep_jobs    'production' (default) | 'step' (Rubin phi 1000 only)
%     ksweep_smoke   true: 50 ns, to check the setup
%
%  Results: results/Shock3D_kSweep/K<mult>_h<step in ps>[_step|_smoke].
%  Production jobs, all at phi = 1000: MT, Rubin with the full interface, and
%  Rubin with interface reduction, without (IRG) and with (IRGSC) the static
%  correction, at n_cc = 16 and 32.
% =====================================================================
vars = {'ksweep_mult', 10; 'ksweep_h', 0.5e-9; 'ksweep_part', 'all'; ...
        'ksweep_jobs', 'production'; 'ksweep_smoke', false};
for i = 1:size(vars, 1)
    if ~exist(vars{i, 1}, 'var') || isempty(eval(vars{i, 1}))
        eval([vars{i, 1} ' = vars{i, 2};']);
    end
end
kmul = ksweep_mult; h = ksweep_h; part = lower(ksweep_part);
jobs_kind = lower(ksweep_jobs); smoke = ksweep_smoke;
clearvars -except kmul h part jobs_kind smoke; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
if ~exist('KirchoffMaterial', 'class')
    run(fullfile(test_root, '..', '..', 'startup.m'));
end
cd(test_root);

%% --- 1. Configuration: Sim1 GA_h05, then the changes ------------------
C = load(fullfile(test_root, 'results', 'Shock3D_Sim1', 'GA_h05', 'run_config.mat'));
cfg = C.cfg;
cfg.array_k_mult = cfg.array_k_mult * kmul;
cfg.h_int        = h;
cfg.save_full_field     = false;     % not needed for this comparison
cfg.save_rom_full_field = false;
cfg.contact_force_dt    = [];
cfg.interface_reduction.mode   = 'global';
cfg.interface_reduction.refine = false;
cfg.array_ccModes = [16 32];

switch jobs_kind
    case 'step'          % step convergence: the full-interface Rubin only
        jobs = {{'Rubin'}, 1000, 0, 0};
    otherwise            % {models, phi, IR enabled, static correction}
        jobs = {{'MT'},    1000, 0, 0; ...
                {'Rubin'}, 1000, 1, 0; ...     % n_cc = 0 is Rubin itself
                {'Rubin'}, 1000, 1, 1};        % baseline skipped
end
if smoke
    cfg.tmax = 50e-9;
    fprintf('*** SMOKE TEST: 50 ns ***\n');
end

tag = sprintf('K%g_h%03.0fps', kmul, h * 1e12);
if strcmp(jobs_kind, 'step'), tag = [tag '_step']; end
if smoke, tag = [tag '_smoke']; end
run_dir = fullfile(test_root, 'results', 'Shock3D_kSweep', tag);
if ~isfolder(run_dir), mkdir(run_dir); end
cfg.test_name = ['Shock3D_kSweep_' tag];
fprintf('k_mult %g (x%g) | h %g ns | part %s | jobs %s\n  -> %s\n', ...
    cfg.array_k_mult, kmul, h * 1e9, part, jobs_kind, run_dir);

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
if any(strcmp(part, {'rom', 'all'})), Struct.compute_eigenmodes(1000);
else, Struct.compute_eigenmodes(10); end

contact = build_interfaces(Struct, cfg);
shock   = shock_forcing(Struct, cfg);
cfg.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
save_run_config(run_dir, cfg, Struct, contact, shock);

%% --- 3. ROMs ------------------------------------------------------------
if any(strcmp(part, {'rom', 'all'}))
    for j = 1:size(jobs, 1)
        c = cfg;
        c.array_linModes = jobs{j, 2};
        c.interface_reduction.enabled = jobs{j, 3};
        c.interface_reduction.static_correction = logical(jobs{j, 4});
        c.interface_reduction.skip_baseline = logical(jobs{j, 4});
        for m = jobs{j, 1}, c.run.(m{1}) = 1; end
        fprintf('\n##### job %d/%d: %s phi %d IR %d SC %d\n', j, size(jobs, 1), ...
            strjoin(jobs{j, 1}, '+'), jobs{j, 2}, jobs{j, 3}, jobs{j, 4});
        t0 = tic;
        run_rom_sweep(Struct, contact, shock, c, run_dir);
        fprintf('##### job %d done in %.1f min\n', j, toc(t0) / 60);
    end
end

%% --- 4. FOM -------------------------------------------------------------
if any(strcmp(part, {'fom', 'all'}))
    c = cfg; c.run.FOM = 1;
    t0 = tic;
    run_fom(Struct, contact, shock, c, run_dir);
    fprintf('##### FOM done in %.1f min\n', toc(t0) / 60);
end
fprintf('\nDone: %s\n', run_dir);
