%% =====================================================================
%  SENSITIVITY CAMPAIGN - 2D benchmark V5, contact stiffness x damping x shock
%
%  Drives test_04_main through cfg_override, one folder per case under
%  results/Sens2D_V5/<case>, for the cases of sens_case_table. Every case runs
%  four passes into its folder:
%
%    1  FOM, h = 0.25 ns
%    2  MT and Rubin (phi 200), full interface, plus Rubin with interface
%       reduction (IR, n_cc 16), h = 0.125 ns
%    3  Rubin phi 200 with interface reduction and static correction (IR+SC),
%       h = 0.125 ns
%    4  Rubin phi 200 with the shock amplitude x (1 + 1e-9), h = 0.125 ns, in
%       <case>/perturbed: against the Rubin of pass 2 it gives the
%       predictability horizon of THAT case, i.e. how long a pointwise
%       comparison with the FOM can mean anything
%
%  WHY TWO STEPS. The FOM is step-converged at 0.25 ns even in the hardest case
%  (k_mult 10, 3e5 g, beta 1.6e-11: 0.010 % against 0.125 ns over 20 us), while
%  the ROMs are not: Rubin phi 200 differs from itself at 0.125 ns by 7.3 %,
%  and from the FOM by 7.3 % at 0.25 ns against 0.017 % at 0.125 ns. At 0.25 ns
%  the ROM error would be mostly time integration. IR and IR+SC are insensitive
%  to the step (their error is the reduction itself). So the FOM keeps the
%  cheap step and the ROMs, which cost little, take the fine one. See
%  results/stepstudy/sens and results/stepstudy/grid.
%
%  The reference case (k_mult 10, beta 1.5e-10, 1e5 g) already exists in the
%  B15 campaign: its FOM (h 0.25 ns, first 100 us of the 300 us run) is copied
%  from there and only the ROMs run.
%
%  One MATLAB per case, in parallel (see launch_sensitivity.sh):
%
%    matlab -batch "case_select = 7; run('test_04_sensitivity.m')"
%
%  case_select = [] runs them all in sequence. A failing pass is logged and the
%  case moves on.
% =====================================================================
if exist('case_select', 'var'), sel = case_select; else, sel = []; end
clearvars -except sel; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);
addpath(test_root);

%% --- Configuration ----------------------------------------------------
phi      = 200;          % MT, Rubin, and the perturbed Rubin
n_cc     = 16;           % 7.5 % of the 212 interface DOFs
tmax     = 100e-6;
h_fom    = 0.25e-9;
h_rom    = 0.125e-9;
pert     = 1e-9;         % relative perturbation of the shock amplitude
b15_fom  = fullfile(test_root, 'results', 'Campaign2D_B15_V5_dir045', 'FOMGA_Q1000_K10.mat');

cases = sens_case_table();
if isempty(sel), sel = 1:numel(cases); end

%% --- Run --------------------------------------------------------------
t_all = tic;
for ic = sel
    c = cases(ic);
    name = fullfile('Sens2D_V5', c.name);
    run_dir = fullfile(test_root, 'results', name);
    fprintf('\n#################################################\n');
    fprintf('  case %d: %s  (k_mult %g, beta %.2e, %g g)\n', ic, c.name, c.k_mult, c.beta, c.impulse_g);
    fprintf('#################################################\n');
    if ~exist(run_dir, 'dir'), mkdir(run_dir); end
    % run_config.mat is rewritten by every pass: the steps are recorded here
    save(fullfile(run_dir, 'case_info.mat'), 'c', 'h_fom', 'h_rom', 'phi', 'n_cc', 'tmax', 'pert');

    base = struct();
    base.mesh_file     = 'DummyStructureAbaqus_V5.inp';
    base.impulse_dir   = [cosd(45), sind(45)];
    base.impulse_g     = c.impulse_g;
    base.array_k_mult  = c.k_mult;
    base.Q_freq        = c.Q_freq;
    base.array_QFactor = c.Q;
    base.tmax          = tmax;
    base.array_linModes = phi;
    base.run_dir_name  = name;

    % pass 1: FOM at the cheap step (or the one from B15)
    if c.is_ref
        copyfile(b15_fom, run_dir);
        fprintf('[sens] reference FOM copied from B15 (h 0.25 ns)\n');
    else
        p1 = base;
        p1.h_int = h_fom;
        p1.run = struct('FOM', 1, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
        p1.interface_reduction = struct('enabled', 0);
        run_pass(test_root, p1, [c.name ' pass 1 FOM']);
    end

    % pass 2: MT, Rubin and Rubin IR at the fine step
    p2 = base;
    p2.h_int = h_rom;
    p2.array_ccModes = n_cc;
    p2.run = struct('FOM', 0, 'MT', 1, 'MC', 0, 'CB', 0, 'Rubin', 1, 'MCB', 0, 'MN', 0);
    p2.interface_reduction = struct('enabled', 1, 'mode', 'global', 'equal_per_face', false, ...
        'refine', false, 'skip_baseline', false, 'static_correction', false);
    run_pass(test_root, p2, [c.name ' pass 2 MT, Rubin, IR']);

    % pass 3: Rubin IR+SC
    p3 = p2;
    p3.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 1, 'MCB', 0, 'MN', 0);
    p3.interface_reduction.skip_baseline = true;
    p3.interface_reduction.static_correction = true;
    run_pass(test_root, p3, [c.name ' pass 3 IR+SC']);

    % pass 4: perturbed Rubin, the horizon
    p4 = base;
    p4.h_int         = h_rom;
    p4.impulse_g     = c.impulse_g * (1 + pert);
    p4.run_dir_name  = fullfile(name, 'perturbed');
    p4.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 1, 'MCB', 0, 'MN', 0);
    p4.interface_reduction = struct('enabled', 0);
    run_pass(test_root, p4, [c.name ' pass 4 perturbed']);
    fprintf('\n[sens] %s done\n', c.name);
end
fprintf('\nSensitivity worker complete in %.1f h\n', toc(t_all) / 3600);

%% =====================================================================
function ok = run_pass(test_root, ovr, label)
%RUN_PASS One call of test_04_main with ovr as cfg_override, timed and guarded.
    t0 = tic;
    try
        call_main(fullfile(test_root, 'test_04_main.m'), ovr);
        ok = true;
        fprintf('\n[sens] %s done in %.1f min\n', label, toc(t0) / 60);
    catch ME
        ok = false;
        fprintf(2, '\n[sens] %s FAILED after %.1f min: %s\n', label, toc(t0) / 60, ME.message);
        for k = 1:numel(ME.stack)
            fprintf(2, '    %s (line %d)\n', ME.stack(k).name, ME.stack(k).line);
        end
    end
end

function call_main(main_file, cfg_override) %#ok<INUSD>
%CALL_MAIN Workspace for test_04_main: it reads cfg_override and clears the rest.
    run(main_file);
end
