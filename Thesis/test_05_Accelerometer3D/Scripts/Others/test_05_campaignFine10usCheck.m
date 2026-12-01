%% TEST_05_CAMPAIGNFINE10USCHECK  Fine mesh, case F1, 10 us: h and basis checks
% =====================================================================
%  Same case and settings as test_05_campaignFine10us (fine mesh
%  Accel3D_V1_F, 1e6 g along +z, half-sine 1 us, k_mult 6.43e-4, 10 us).
%  RM-IR-SC n_L = 87, m = 500 leaves the FOM after about 6 us; these runs
%  tell whether that comes from the step or from the basis:
%    - RM-IR-SC m 500,  n_L 87,  h = 0.0625 ns  -> CampaignFine_F1_10us_h0625
%    - RM-IR-SC m 500,  n_L 702, h = 0.125 ns   -> CampaignFine_F1_10us
%    - RM-IR-SC m 1000, n_L 87,  h = 0.125 ns   -> CampaignFine_F1_10us
%  One after the other (no parallel runs: the CPU times are compared). The
%  contact force is saved at every step at both h.
%
%     matlab -batch "run('test_05_campaignFine10usCheck.m')"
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
cfg.h_int               = 0.125e-9;  % set per run below
cfg.contact_force_dt    = 0.125e-9;  % force at every step, set per run below
cfg.tmax                = 10e-6;
cfg.save_rom_full_field = false;
cfg.test_name           = 'CampaignFine_F1_10us';

%% --- Runs: {model, m, n_cc, static correction, h} -------------------------
runs = { 'Rubin',  500,   87,  true,  0.0625e-9
         'Rubin',  500,  702,  true,  0.125e-9
         'Rubin', 1000,   87,  true,  0.125e-9 };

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

% results folder: the 10 us campaign one at h = 0.125 ns, with _h0625 at h/2
for h = unique([runs{:, 5}])
    ch = run_cfg(cfg, h);
    run_dir = fullfile(test_root, 'results', 'THESIS', ch.test_name);
    if ~isfolder(run_dir), mkdir(run_dir); end
    if ~isfile(fullfile(run_dir, 'run_config.mat'))
        save_run_config(run_dir, ch, Struct, contact, shock);
    end
end

%% --- Run -----------------------------------------------------------------------
for i = 1:size(runs, 1)
    [model, m, cc, sc, h] = runs{i, :};
    c = run_cfg(cfg, h);
    run_dir = fullfile(test_root, 'results', 'THESIS', c.test_name);
    c.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
    c.run.(model) = 1;
    c.array_linModes = m;
    c.array_ccModes  = cc;
    c.interface_reduction = struct('enabled', ~isempty(cc), 'mode', 'global', ...
        'equal_per_face', true, 'static_correction', sc, 'skip_baseline', true);
    fprintf('\n##### [%d/%d] %s m %d n_cc %s SC %d h %.4g ns -> %s (%s)\n', i, size(runs, 1), ...
        model, m, mat2str(cc), sc, 1e9 * h, c.test_name, char(datetime('now', 'Format', 'dd/MM HH:mm')));
    run_rom_sweep(Struct, contact, shock, c, run_dir);
end
fprintf('\nAll runs done (%s)\n', char(datetime('now', 'Format', 'dd/MM HH:mm')));

function c = run_cfg(cfg, h)
% Step and force sampling of one run; at h other than 0.125 ns the results
% go to a folder of their own (h = 0.0625 ns -> _h0625).
    c = cfg;
    c.h_int = h;
    c.contact_force_dt = h;
    if abs(h - 0.125e-9) > 1e-15
        c.test_name = sprintf('%s_h%04d', cfg.test_name, round(h * 1e13));
    end
end
