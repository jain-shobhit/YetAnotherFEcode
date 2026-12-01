%% =====================================================================
%  SIMULATION MAIN - 3D accelerometer, ROMs with a cached modal basis
%
%  Same configuration as test_05_main, plus a BASIS CACHE: the normal modes
%  and Rubin's attachment modes (Psi_a = Kc \ F_int) are computed once, saved
%  in cache/ and reused by every later run on the same model and interface.
%  Without the cache each run solves the same eigenproblem three times
%  (structure, MT, Rubin) and Kc \ F_int once per phi: on the fine mesh about
%  4 min each eigs and 12 min Psi_a.
%
%    FeStructure       mesh, material, node sets, boundary conditions, modes
%    build_interfaces  contact operator and interface bookkeeping
%    basis_cache       modes and Psi_a: load, or compute and save
%    shock_forcing     separable impulsive forcing and reference energy
%    run_fom           reference full-order runs, with the contact diagnostic
%    run_rom_sweep     every reduction method over the requested sweep
%
%  The cache file is tied to mesh, material, boundary conditions and contact
%  DOFs: a file built for another model is refused (basis_cache:Mismatch), and
%  the file name carries mesh and interface size so different setups do not
%  collide. Delete the file to force a recomputation.
% =====================================================================
clear; close all; clc;

%% --- 0. PATHS ---------------------------------------------------------
test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));

% YaFEc startup.
if isempty(which('KirchoffMaterial'))
    run(fullfile(test_root, '..', '..', 'startup.m'));
end

cd(test_root);

%% --- 1. CONFIGURATION -------------------------------------------------

% --- Mesh ---
cfg.mesh_file    = 'Accel3D_V1_F.mat';   % see mesh/README.md
cfg.element_type = 'WED15';

% --- Material ---
% UNITS: TDK mesh works in the consistent system um / MPa / kg.
cfg.E   = 168e3;      % [MPa]     (168 GPa)
cfg.nu  = 0.23;
cfg.rho = 2.33e-15;   % [kg/um^3] (2330 kg/m^3)

% --- Node sets, by geometric predicate ---
z_top = 30.3;              % upper face of the proof mass
z_bot = 0.0;               % lower face
z_anc = [52.3, -2.18];     % the two anchoring levels
tol   = 1e-3;              % tolerance on the coordinates

tab = { 'A', [-202.875 -172.875], [-115.000 -105.000]
        'B', [ 172.875  202.875], [-115.000 -105.000]
        'C', [-151.350 -121.350], [ 139.825  149.825]
        'D', [ 162.875  192.875], [ 139.825  149.825] };

box = @(x, y, z) [x(1)-tol x(2)+tol; y(1)-tol y(2)+tol; z-tol z+tol];
for it = 1:size(tab, 1)
    cfg.node_sets.(['stop_' tab{it,1} '_top']) = ...
        struct('box', box(tab{it,2}, tab{it,3}, z_top));
    cfg.node_sets.(['stop_' tab{it,1} '_bot']) = ...
        struct('box', box(tab{it,2}, tab{it,3}, z_bot));
end

cfg.node_sets.anchor = [struct('box', [-inf inf; -inf inf; z_anc(1)-tol z_anc(1)+tol]), ...
                        struct('box', [-inf inf; -inf inf; z_anc(2)-tol z_anc(2)+tol])];
cfg.bc_sets = {'anchor'};

% --- Contact interfaces ---
gap_top = 4.0;            % [um]
gap_bot = 2.0;            % [um]

k = 0;
for it = 1:size(tab, 1)
    for face = {'top', [0 0 1], gap_top; 'bot', [0 0 -1], gap_bot}'
        k = k + 1;
        cfg.interfaces(k).set    = ['stop_' tab{it,1} '_' face{1}];
        cfg.interfaces(k).normal = face{2};
        cfg.interfaces(k).gap    = face{3};
        cfg.interfaces(k).dofs   = 'normal';
    end
end

% --- Methods to run ---
cfg.run.FOM   = 0;
cfg.run.MT    = 1;
cfg.run.MC    = 0;
cfg.run.CB    = 0;
cfg.run.Rubin = 1;
cfg.run.MCB   = 0;
cfg.run.MN    = 0;

% --- Interface reduction (CB and Rubin only) ---
cfg.interface_reduction.enabled = 1;
cfg.interface_reduction.skip_baseline = false;   % true: only the IR models, no full Rubin
cfg.interface_reduction.mode    = 'global';      % 'global' | 'per_interface'
cfg.interface_reduction.equal_per_face = true;
cfg.interface_reduction.static_correction = true;
cfg.array_ccModes  = [87, 702];   % [22,44,87,175,351,702,1405]

% --- Sweep ---
cfg.array_linModes = [500];

% --- Basis cache ---
% Modes stored in the cache. A run with phi equal to this number is
% bit-identical to one without the cache; a smaller phi takes the first
% columns, equal to rounding. Set it to the largest phi you plan to use, so
% the file is not extended later (an extension recomputes the modes, and the
% runs with a smaller phi would then change at rounding level).
cfg.basis_cache_modes = max(cfg.array_linModes);
cfg.basis_cache_dir   = fullfile(test_root, 'cache');

% --- Damping ---
cfg.Q_freq         = [7e3, 50e6];    % anchor frequencies [Hz]
cfg.array_QFactor  = [5,  200];
cfg.array_k_mult   = 10*6.43e-5;     % contact stiffness as a multiple of max(diag(K))

% --- Impulsive forcing ---
cfg.impulse_g   = 1e6;        % amplitude [g]
cfg.impulse_dir = [0 0 1];    % direction in space, normalized afterwards
cfg.g_value     = 9.81e6;     % gravity in um/s^2: the mesh is in um, not m
cfg.t_shock     = 1e-6;       % half-sine duration [s]

% --- Integration ---
cfg.dt        = 0.125e-9;
cfg.tmax      = 5e-6;
cfg.RelTol    = 1e-4;         % ROM
cfg.RelTolFOM = 1e-8;         % FOM
cfg.output_stride = 10;       % output every N steps of dt
cfg.integrator    = 'genalpha';       % 'ode15s' | 'genalpha' | 'newmark'
cfg.h_int         = 0.125e-9;         % fixed step of the second-order schemes
cfg.rho_inf       = 0.6;              % genalpha only
cfg.newmark_alpha = 0;                % newmark only
% Store the full displacement field of the FOM.
cfg.save_full_field = true;
cfg.contact_force_dt = cfg.h_int;
cfg.test_name = sprintf('Shock3D_%dg_%.1es', cfg.impulse_g, cfg.tmax);

%% --- 2. RESULTS DIRECTORY ---------------------------------------------
run_dir = fullfile('results', sprintf('%s_%s', cfg.test_name, ...
    char(datetime('now', 'Format', 'yyyy-MM-dd_HH-mm'))));
if ~exist(run_dir, 'dir'), mkdir(run_dir); end
fprintf('Results directory: %s\n\n', run_dir);

%% --- 3. MODEL ---------------------------------------------------------
Struct = FeStructure();
Struct.mesh_file    = cfg.mesh_file;
Struct.element_type = cfg.element_type;
Struct.E            = cfg.E;
Struct.nu           = cfg.nu;
Struct.rho          = cfg.rho;
Struct.set_specs    = cfg.node_sets;
Struct.bc_sets      = cfg.bc_sets;
Struct.build();
Struct.describe_node_sets();

if Struct.n_dim ~= 3
    error('MAIN:Not3D', ...
        'This main is for a 3D model, but the mesh has %d dimensions.', Struct.n_dim);
end

%% --- 4. CONTACT AND BASIS CACHE ----------------------------------------
% The interface comes first: Psi_a needs the contact DOFs. build_interfaces
% uses K only, not the modes, so the order changes nothing else.
contact = build_interfaces(Struct, cfg);

if cfg.basis_cache_modes < max(cfg.array_linModes)
    error('MAIN:CacheModes', ...
        'cfg.basis_cache_modes (%d) is below the largest phi of the sweep (%d).', ...
        cfg.basis_cache_modes, max(cfg.array_linModes));
end
if ~exist(cfg.basis_cache_dir, 'dir'), mkdir(cfg.basis_cache_dir); end
[~, mesh_name] = fileparts(cfg.mesh_file);
cache_file = fullfile(cfg.basis_cache_dir, ...
    sprintf('basis_%s_nbnd%d.mat', mesh_name, contact.n_bnd));
basis_cache(Struct, contact, cfg.basis_cache_modes, cache_file);

Struct.compute_eigenmodes(max(cfg.array_linModes));   % from the cache

% Reference check against the previous thesis.
fprintf('\nFirst frequencies [kHz]: ');
fprintf('%.2f ', Struct.frequencies(1:min(5, numel(Struct.frequencies)))/1e3);
fprintf('\n(previous thesis: 7.08 7.83 9.41 111.00 119.00)\n\n');

shock = shock_forcing(Struct, cfg);
check_cc_modes(cfg, contact);

%% --- 5. RUN -----------------------------------------------------------
save_run_config(run_dir, cfg, Struct, contact, shock);

if cfg.run.FOM
    run_fom(Struct, contact, shock, cfg, run_dir);
end
run_rom_sweep(Struct, contact, shock, cfg, run_dir);

fprintf('\n=========================================\n');
fprintf('  Benchmark complete.\n  Results in: %s\n', run_dir);
fprintf('=========================================\n');
