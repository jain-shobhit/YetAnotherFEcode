%% =====================================================================
%  SIMULATION MAIN - 2D benchmark, FOM vs ROM with unilateral contact
%
%  Same structure as test_05_main: everything below the configuration is a
%  call, and the machinery lives in Thesis/Src, shared with the 3D model. To
%  set up a run, edit section 1 and nothing else.
%
%    FeStructure       mesh, material, node sets, boundary conditions, modes
%    build_interfaces  contact operator and interface bookkeeping
%    shock_forcing     separable impulsive forcing and reference energy
%    run_fom           reference full-order runs, with the contact diagnostic
%    run_rom_sweep     every reduction method over the requested sweep
%
%  Available methods:
%    FOM     full model, penalty contact (cfg.integrator)
%    MT      modal truncation, projected penalty (cfg.integrator)
%    MC      Milman-Chu, projected penalty (cfg.integrator)
%    CB      Hurty/Craig-Bampton fixed-interface CMS, penalty (cfg.integrator)
%    Rubin   free-interface CMS, penalty (cfg.integrator)
%    MCB     massless Craig-Bampton, exact set-valued contact (LCP + leapfrog)
%    MN      massless MacNeal,       exact set-valued contact (LCP + leapfrog)
%
%  CB and Rubin keep the interface as physical coordinates at the head of the
%  reduced vector, so they can take a secondary interface reduction: see
%  cfg.interface_reduction below and Src/interface_reduction.m.
%
%  Results go to results/<test_name>_<timestamp>/ (or results/<run_dir_name>/),
%  together with
%  run_config.mat holding the full configuration: the post-processing reads
%  it from there and needs no prior knowledge of the model.
%
%  The standalone main this replaces (ode15s only) is in
%  +archive/scripts/test_04_main_legacy.m.
%
%  Set cfg_override (a struct, nested like cfg) before calling to change the
%  configuration from another script without editing this one: its fields
%  replace those of section 1. It is consumed and cleared here, so running
%  the main by hand ALWAYS uses section 1 as written.
% =====================================================================
if exist('cfg_override', 'var') && isstruct(cfg_override)
    main_override = cfg_override;
else
    main_override = struct();
end
clearvars -except main_override; close all; clc;

%% --- 0. PATHS ---------------------------------------------------------
test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));

% YaFEc itself, if the session has not been initialised yet. Without this the
% run only works after startup.m has been called by hand, which is fine in an
% interactive session and fails in a batch one (matlab -batch starts cold).
if isempty(which('KirchoffMaterial'))
    run(fullfile(test_root, '..', '..', 'startup.m'));
end

cd(test_root);

%% --- 1. CONFIGURATION -------------------------------------------------

% --- Mesh ---
% V5: folded springs, four bumpstops (T, B, L, R), refined on the contact
% faces. The node sets, anchors included, come from the .inp.
cfg.mesh_file    = 'DummyStructureAbaqus_V5.inp';
cfg.element_type = 'TRI3';

% --- Material ---
% SI units: the .inp is in metres. These are the FeStructure defaults, which
% is what every earlier 2D run used; they are written here so that the run
% does not depend on them.
cfg.E         = 165e9;    % [Pa]
cfg.nu        = 0.25;
cfg.rho       = 2330;     % [kg/m^3]
cfg.thickness = 10e-6;    % out-of-plane thickness [m]

% --- Contact interfaces ---
%   label | direction (1 = X, 2 = Y) | signed gap [m]
% The SIGN of the gap tells which side the wall is on:
%   gap > 0  wall along the positive direction of the DOF (penetrates if q > gap)
%   gap < 0  wall along the negative direction of the DOF (penetrates if q < gap)
% The labels must exist in the .inp as *Nset, nset=ContactInterface_<label>.
% For a single-interface model (*Nset, nset=ContactInterface) the label is
% 'C' and the table collapses to a single row.
%
% contact_operator() reads this table and turns each row into a wall normal
% (the axis, with the sign of the gap) plus a positive distance. It also
% accepts a richer struct form, needed for a wall that is not normal to an
% axis or not parallel to the contacting surface:
%
%   cfg.interfaces(1).set    = 'R';
%   cfg.interfaces(1).normal = [cosd(5) sind(5)];   % towards the wall
%   cfg.interfaces(1).plane  = struct('point', p0); % a point of the wall
%   cfg.interfaces(1).dofs   = 'all';               % oblique: keep every DOF
%
% With 'plane' the gap is computed node by node, so it varies along the
% surface exactly as the two planes diverge. See contact_operator.m.
% The table form is what test_04_postProcessing expects (it reads .dir and
% the signed .gap, restored in section 4).
cfg.interfaces = { ...
    'T', 2,  5.0e-6 ; ...   % wall on the positive Y side
    'B', 2, -1.5e-6 ; ...   % wall on the negative Y side
    'L', 1, -5.0e-6 ; ...   % wall on the negative X side
    'R', 1,  1.5e-6 };      % wall on the positive X side

% Local contact frames: the DOFs of every contact node are rotated so that the
% first one is the wall normal. Needed for an oblique wall to keep ONE interface
% DOF per node with dofs = 'normal' (otherwise dofs = 'all'). For walls normal
% to an axis it only flips signs and changes no result.
cfg.local_contact_frames = false;

% --- Methods to run ---
% The thesis compares MT, CB and Rubin against the FOM; MC, MCB and MN are
% kept available but are not part of it.
cfg.run.FOM   = 1;
cfg.run.MT    = 1;
cfg.run.MC    = 0;
cfg.run.CB    = 1;
cfg.run.Rubin = 1;
cfg.run.MCB   = 0;
cfg.run.MN    = 0;

% --- Interface reduction (CB and Rubin only) ---
% Secondary modal reduction of the interface partition: the n_bnd physical
% interface DOFs are replaced by a few characteristic constraint (CC) modes.
%   mode = 'global'         one eigenproblem on the coupled boundary partition
%                           (Kuether et al. 2017)
%   mode = 'per_interface'  one eigenproblem per contact face, modes pooled and
%                           sorted by frequency (Aoyama et al. / H-CC flavour).
%                           Localizes the basis per face, which matters when the
%                           contact itself is localized on one face at a time.
% When enabled, the methods eligible for it are run BOTH without reduction and
% at every value of array_ccModes, so the baseline is always available.
% Setting a value equal to n_bnd means no truncation: same model, but through
% the same code path as the reduced ones. Keep it in the sweep as the control
% point that separates the effect of the truncation from that of the change of
% contact evaluation path (direct -> projected).
% The CC modes are always computed from the Guyan pencil: the static
% condensation of the structure onto the contact DOFs, i.e. the interface modes
% of Bourquin (1991, 1992). Reproduces Tran, Comput. Struct. 79 (2001), Sec. 3.3
% for the free-interface methods: the Ritz subspace is the same as his
% Eq. (19)-(20) up to a change of generalized coordinates. For CB it is
% identical to the ROM's own boundary block (Kuether et al. 2017). The ROM's own
% block used to be an option and was removed: it is DEGENERATE for Rubin, whose
% interface block is spanned by residual attachment modes with no low-frequency
% content, so the contact response collapses (measured here: 94% of the FOM
% interface motion unrepresentable at n_cc = 6, GRE = 100%; on the 3D model
% 111% error from the first instant).
cfg.interface_reduction.enabled = 1;
% 'global' since October 2026, as in the 3D campaigns: on this model it beat
% 'per_interface' by three to four orders of magnitude.
cfg.interface_reduction.mode    = 'global';
% equal_per_face applies only to mode 'per_interface': when true, every contact
% face gets the SAME number of CC modes (array_ccModes distributed evenly, so
% k modes per interface means array_ccModes = k * number_of_faces). When false,
% the modes are pooled across faces and chosen by frequency, so a softer face
% takes more of them. The total, hence the reduced size and the file name, is
% array_ccModes either way, so the two are directly comparable in the plots.
cfg.interface_reduction.equal_per_face = false;
% static_correction = put back what the truncation throws away, instead of
% pretending it is not there. The CC modes above n_cc sit at 1e8-1e9 Hz against
% an excitation of about 1 MHz, so they carry no dynamics: they only deflect,
% quasi-statically, under the contact load. That deflection is the LOCAL
% COMPLIANCE of the interface, and a truncated model without it is artificially
% RIGID exactly where the contact is evaluated.
%
% Switching this on restores it in closed form: the contact spring is put in
% series with that compliance. It adds NO state to the ODE - the reduced size is
% unchanged - and only the contact force law changes. It is inactive by
% construction when n_cc = n_bnd, where there is nothing to restore.
%
% Measured on the 3D model, Rubin phi = 200 over 10 us (error against the FOM):
%   n_cc =  16    11.34% -> 6.39%
%   n_cc =  64     4.93% -> 1.03%
%   n_cc = 128     1.05% -> 0.204%
%
% Applies to the penalty methods with interface reduction (CB, Rubin). The
% massless models (MCB, MN) solve the contact by a different route and ignore it.
cfg.interface_reduction.static_correction = false;
% refine = correct the CC basis itself (Ahn et al. 2022) instead of the contact
% law. Did not help on the 3D model: see test_05_main for the measurements.
cfg.interface_reduction.refine = false;
% skip_baseline = do not rerun CB and Rubin without interface reduction. For
% a second pass into a folder that already holds them (see run_dir_name).
cfg.interface_reduction.skip_baseline = false;
% n_bnd = 212 on V5 (81 + 81 + 25 + 25): it is the control point.
% cfg.array_ccModes = [8, 16, 32, 64, 106, 212];
cfg.array_ccModes  = [10, 20, 40, 81];

% --- Sweep ---
cfg.array_linModes = [100, 200, 300];

% --- Damping ---
% Rayleigh, C = alpha*M + beta*K, so 1/Q(f) = alpha/(2*pi*f) + 2*pi*f*beta.
% Two anchors fix alpha and beta and EVERYTHING ELSE IS EXTRAPOLATION, so the
% anchor FREQUENCIES matter at least as much as the quality factors.
%
% cfg.Q_freq decides how array_QFactor is read, and nothing else does:
%   Q_freq ABSENT   array_QFactor is a sweep, one Q per case, applied at both
%                   anchors, which are the first two natural frequencies.
%   Q_freq PRESENT  array_QFactor holds exactly two values, one per anchor.
%                   Row or column makes no difference, and there is no sweep -
%                   run the main twice to compare two dampings.
%
% Leaving Q_freq out pins both anchors within 10% of each other, so asking for
% Q = 1000 there quietly gives Q = 15 at 1 MHz and Q = 3 at 5 MHz: 17% of
% critical on exactly the frequencies the contact excites. The parametrisation
% used at TDK pins them where the physics is:
%
%   cfg.Q_freq        = [30e3, 5e6];
%   cfg.array_QFactor = [300, 5000];      % Q = 300 at 30 kHz, 5000 at 5 MHz
cfg.array_QFactor  = 1000;
cfg.Q_freq         = [];          % [] = anchors on the first two modes
% cfg.Q_freq        = [30e3, 5e6];   % <- uncomment these two for the TDK anchors
% cfg.array_QFactor = [300, 5000];
cfg.array_k_mult   = 10;          % contact stiffness as a multiple of max(diag(K))
                                  % (ignored by the massless models MCB/MN)

% --- Impulsive forcing ---
cfg.impulse_g   = 1e5;        % amplitude [g]
cfg.impulse_dir = [1 0];      % direction in the XY plane, normalized afterwards
cfg.g_value     = 9.81;       % gravity in m/s^2: this mesh is in metres
cfg.t_shock     = 10e-7;      % half-sine duration [s]

% --- Integration ---
% dt is the output grid unit (t_out = 0 : output_stride*dt : tmax) and the
% fixed step of the massless leapfrog (MCB, MN), which has a stability limit:
% at ten times this step it diverged to 1e176 on this model.
cfg.dt            = 0.5e-8;
cfg.tmax          = 50e-6;
cfg.output_stride = 10;       % output every N steps of dt (50 ns)
cfg.RelTol        = 1e-9;     % ode15s only, ROM
cfg.RelTolFOM     = 1e-10;    % ode15s only, FOM (tighter reference)

% --- Integrator for the FOM and the penalty ROMs ---
% 'ode15s'    adaptive, error controlled, factorises a 2n x 2n state-space
%             Jacobian. What every 2D run before October 2026 used.
% 'genalpha'  generalized-alpha, fixed step h_int, n x n iteration matrix.
%             rho_inf sets the numerical damping of the high frequencies:
%             1 is none. The 3D campaign (Sim1, Sim2) used 0.6.
% 'newmark'   Newmark, fixed step. newmark_alpha = 0 is the trapezoidal rule,
%             conservative in energy and free of numerical damping.
% The SAME integrator runs the FOM and every penalty ROM, so the measured
% reduction error does not contain the difference between two schemes. The
% massless models always use their own leapfrog at step dt.
%
% h_int has NOT been verified on this model yet: the 3D value is the starting
% point. Run a step study on a short window before trusting a long run.
cfg.integrator    = 'genalpha';     % 'ode15s' | 'genalpha' | 'newmark'
cfg.h_int         = 0.5e-9;         % fixed step of the second-order schemes [s]
cfg.rho_inf       = 0.6;            % genalpha only
cfg.newmark_alpha = 0;              % newmark only
% Tolerance on the Newton residual of each step (norm(r)/c0), the SAME for the
% FOM and every ROM. Not a discretisation tolerance - that is h_int.
cfg.newton_tol    = 1e-6;
% Contact force saved by the solver (y_contact.(face).force/.pen and
% contact_force). [] = on the output grid; a multiple of h_int resolves the
% impacts shorter than the output spacing.
cfg.contact_force_dt = [];

% Store the full displacement field (free DOFs x output instants). Needed only
% to draw the deformed mesh; 6484 DOFs x 1001 instants is about 50 MB.
cfg.save_full_field     = false;    % FOM
cfg.save_rom_full_field = false;    % every ROM

% --- Results folder ---
% Empty = results/<test_name>_<timestamp>, a new folder per run. A fixed name
% lets several passes write into the SAME folder, e.g. a second pass that
% adds the statically corrected models with skip_baseline = true: the file
% names already tell the variants apart, and run_config.mat is rewritten by
% each pass with the same model, interfaces and output grid.
cfg.run_dir_name = '';

cfg = merge_override(cfg, main_override);
clear main_override;

% --- Test name ---
cfg.test_name = sprintf('Shock_%dg_%.1es_%s', cfg.impulse_g, cfg.tmax, cfg.integrator);

%% --- 2. RESULTS DIRECTORY ---------------------------------------------
if isempty(cfg.run_dir_name)
    run_dir = fullfile('results', sprintf('%s_%s', cfg.test_name, ...
        char(datetime('now', 'Format', 'yyyy-MM-dd_HH-mm'))));
else
    run_dir = fullfile('results', cfg.run_dir_name);
end
if ~exist(run_dir, 'dir'), mkdir(run_dir); end
fprintf('Results directory: %s\n\n', run_dir);

%% --- 3. MODEL ---------------------------------------------------------
Struct = FeStructure();
Struct.mesh_file    = cfg.mesh_file;
Struct.element_type = cfg.element_type;
Struct.E            = cfg.E;
Struct.nu           = cfg.nu;
Struct.rho          = cfg.rho;
Struct.thickness    = cfg.thickness;
Struct.build();
if isfield(cfg, 'local_contact_frames') && cfg.local_contact_frames
    Struct.set_contact_frames(cfg.interfaces);
end
Struct.describe_node_sets();

if Struct.n_dim ~= 2
    error('MAIN:Not2D', ...
        'This main is for a 2D model, but the mesh has %d dimensions.', Struct.n_dim);
end

Struct.compute_eigenmodes(max(cfg.array_linModes));

%% --- 4. CONTACT AND FORCING -------------------------------------------
contact = build_interfaces(Struct, cfg);

% Every declared label must exist in the .inp file.
labels  = cfg.interfaces(:, 1)';
missing = setdiff(labels, Struct.set_labels);
if ~isempty(missing)
    error('MAIN:MissingInterface', ...
        ['Interfaces {%s} do not exist in %s.\n' ...
         'Interfaces available in the file: {%s}'], ...
        strjoin(missing, ', '), cfg.mesh_file, strjoin(Struct.set_labels, ', '));
end
unused = setdiff(Struct.set_labels, labels);
if ~isempty(unused)
    fprintf('[note] Node sets present in the .inp but not used: %s\n', strjoin(unused, ', '));
end

% The 2D post-processing picks the plotted component from .dir and draws the
% wall at the SIGNED gap. build_interfaces stores the normal and a positive
% gap, which is all the solvers need; the two legacy fields are put back from
% the table, so the files keep the contract test_04_postProcessing expects.
% Every helper in Src reads the gap through abs() or gap_nodes, so the sign
% changes nothing else.
if iscell(cfg.interfaces)
    for i = 1:size(cfg.interfaces, 1)
        lbl = cfg.interfaces{i, 1};
        contact.Interfaces.(lbl).dir = cfg.interfaces{i, 2};
        contact.Interfaces.(lbl).gap = cfg.interfaces{i, 3};
    end
end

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

% =====================================================================
function cfg = merge_override(cfg, ovr)
%MERGE_OVERRIDE Replace the fields of cfg with those of ovr, recursing into
% structs, so that cfg_override.run.FOM = 1 leaves the other methods alone.
% A field that does not exist in cfg is an error: a typo would otherwise run
% the default configuration without saying so.
    for f = fieldnames(ovr)'
        name = f{1};
        if ~isfield(cfg, name)
            error('MAIN:BadOverride', 'cfg_override.%s is not a configuration field.', name);
        end
        if isstruct(ovr.(name)) && isstruct(cfg.(name)) && isscalar(cfg.(name))
            cfg.(name) = merge_override(cfg.(name), ovr.(name));
        else
            cfg.(name) = ovr.(name);
        end
        fprintf('[override] cfg.%s\n', name);
    end
end
