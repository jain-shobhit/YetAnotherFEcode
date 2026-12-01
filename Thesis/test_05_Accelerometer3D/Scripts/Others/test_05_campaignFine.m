%% TEST_05_CAMPAIGNFINE  Thesis runs on the fine mesh, case F1, at h = 0.125 ns
% =====================================================================
%  Fine mesh Accel3D_V1_F, 1e6 g along +z, half-sine 1 us, k_mult 6.43e-4,
%  5 us. The reference is Rubin full m 500 (run of 2026-10-27_22-41).
%  Runs one after the other, every result in results/THESIS/CampaignFine_F1.
%
%     matlab -batch "run('test_05_campaignFine.m')"
% =====================================================================
clear; clc;
test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
if ~exist('KirchoffMaterial', 'class')
    run(fullfile(test_root, '..', '..', 'startup.m'));
end
cd(test_root);

%% --- Configuration ------------------------------------------------------
cfg.mesh_file    = 'Accel3D_V1_F.mat';
cfg.element_type = 'WED15';
cfg.E   = 168e3;      % [MPa]
cfg.nu  = 0.23;
cfg.rho = 2.33e-15;   % [kg/um^3]

z_top = 30.3; z_bot = 0.0; z_anc = [52.3, -2.18]; tol = 1e-3;
tab = { 'A', [-202.875 -172.875], [-115.000 -105.000]
        'B', [ 172.875  202.875], [-115.000 -105.000]
        'C', [-151.350 -121.350], [ 139.825  149.825]
        'D', [ 162.875  192.875], [ 139.825  149.825] };
box = @(x, y, z) [x(1)-tol x(2)+tol; y(1)-tol y(2)+tol; z-tol z+tol];
for it = 1:size(tab, 1)
    cfg.node_sets.(['stop_' tab{it,1} '_top']) = struct('box', box(tab{it,2}, tab{it,3}, z_top));
    cfg.node_sets.(['stop_' tab{it,1} '_bot']) = struct('box', box(tab{it,2}, tab{it,3}, z_bot));
end
cfg.node_sets.anchor = [struct('box', [-inf inf; -inf inf; z_anc(1)-tol z_anc(1)+tol]), ...
                        struct('box', [-inf inf; -inf inf; z_anc(2)-tol z_anc(2)+tol])];
cfg.bc_sets = {'anchor'};

k = 0;
for it = 1:size(tab, 1)
    for face = {'top', [0 0 1], 4.0; 'bot', [0 0 -1], 2.0}'
        k = k + 1;
        cfg.interfaces(k).set    = ['stop_' tab{it,1} '_' face{1}];
        cfg.interfaces(k).normal = face{2};
        cfg.interfaces(k).gap    = face{3};
        cfg.interfaces(k).dofs   = 'normal';
    end
end

cfg.Q_freq        = [7e3, 50e6];
cfg.array_QFactor = [5, 200];
cfg.array_k_mult  = 6.43e-4;
cfg.impulse_g     = 1e6;
cfg.impulse_dir   = [0 0 1];
cfg.g_value       = 9.81e6;      % um/s^2
cfg.t_shock       = 1e-6;

cfg.integrator          = 'genalpha';
cfg.rho_inf             = 0.6;
cfg.newton_tol          = 1e-6;
cfg.RelTol              = 1e-4;
cfg.dt                  = 1e-9;      % output every output_stride*dt = 10 ns
cfg.output_stride       = 10;
cfg.h_int               = 0.125e-9;
cfg.contact_force_dt    = 0.125e-9;  % force at every step
cfg.tmax                = 5e-6;
cfg.save_rom_full_field = false;
cfg.test_name           = 'CampaignFine_F1';

%% --- Runs: {model, m, n_cc, static correction} ----------------------------
% The n_cc of one row share the offline phase (eigs, Psi_a, Guyan pencil).
runs = { 'MT',    500,  [],                              false
         'Rubin', 500,  [22 44 87 175 351 702 1405],     true
         'MT',    1000, [],                              false
         'Rubin', 500,  [22 87 351 1405],                false
         'Rubin', 200,  87,                              true
         'Rubin', 1000, 87,                              true
         'MT',    2000, [],                              false };
% Rubin full (reference), ~52 h: already available from 2026-10-27_22-41.
% runs(end+1, :) = {'Rubin', 500, [], false};

%% --- Model -------------------------------------------------------------------
Struct = FeStructure();
Struct.mesh_file    = cfg.mesh_file;
Struct.element_type = cfg.element_type;
Struct.E            = cfg.E;
Struct.nu           = cfg.nu;
Struct.rho          = cfg.rho;
Struct.set_specs    = cfg.node_sets;
Struct.bc_sets      = cfg.bc_sets;
Struct.build();
Struct.compute_eigenmodes(max([runs{:, 2}]));   % run_rom_sweep reads the frequencies
contact = build_interfaces(Struct, cfg);
shock   = shock_forcing(Struct, cfg);

run_dir = fullfile(test_root, 'results', 'THESIS', cfg.test_name);
if ~isfolder(run_dir), mkdir(run_dir); end
save_run_config(run_dir, cfg, Struct, contact, shock);

%% --- Run -----------------------------------------------------------------------
for i = 1:size(runs, 1)
    [model, m, cc, sc] = runs{i, :};
    c = cfg;
    c.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
    c.run.(model) = 1;
    c.array_linModes = m;
    c.array_ccModes  = cc;
    c.interface_reduction = struct('enabled', ~isempty(cc), 'mode', 'global', ...
        'equal_per_face', true, 'static_correction', sc, 'skip_baseline', true);
    fprintf('\n##### [%d/%d] %s m %d n_cc %s SC %d (%s)\n', i, size(runs, 1), ...
        model, m, mat2str(cc), sc, char(datetime('now', 'Format', 'dd/MM HH:mm')));
    run_rom_sweep(Struct, contact, shock, c, run_dir);
end
fprintf('\nAll runs done: %s\n', run_dir);
