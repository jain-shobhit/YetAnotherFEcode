%% =====================================================================
%  SENSITIVITY CAMPAIGN, FORCE AT EVERY STEP - 2D benchmark V5
%
%  Same 24 cases as test_04_sensitivity (k_mult x beta x shock, 45 deg), but
%  rerun over the first 25 us only and with the contact force sampled at every
%  integration step (cfg.contact_force_dt = h_int). The campaign of
%  test_04_sensitivity saves the force every 50 ns, while an impact is a burst
%  of ~2 ns, so the per-node impulse e_I of the validation chapter
%  (test_04_impactErrors: relative 2-norm of the difference of the impulses per
%  node from t = 0 to 2 us after the end of the second FOM impact) cannot be
%  computed from it. The window of the first two impacts ends before 20.4 us in
%  every case (W2 <= 18.4 us + 2 us), so 25 us is enough.
%
%  Passes per case, same steps as test_04_sensitivity:
%    1  FOM, h = 0.25 ns
%    2  MT, Rubin (phi 200) and Rubin IR (n_cc 16), h = 0.125 ns
%    3  Rubin IR+SC, h = 0.125 ns
%  No perturbed run and no copy of the B15 FOM (it has no per-step force).
%  The 3D damping law cases are not run (they are not drawn any more).
%
%  One MATLAB per worker, 6 in parallel, worker w takes cases w, w+6, w+12, w+18
%  (one per k_mult, so the workers have the same load):
%
%    matlab -batch "case_select = [1 7 13 19]; run('test_04_sensForce.m')"
%
%  Output: results/Sens2D_V5_force/<case>
% =====================================================================
if exist('case_select', 'var'), sel = case_select; else, sel = []; end
clearvars -except sel; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);
addpath(test_root);

%% --- Configuration ----------------------------------------------------
phi      = 200;
n_cc     = 16;
tmax     = 25e-6;
h_fom    = 0.25e-9;
h_rom    = 0.125e-9;

cases = sens_case_table();
cases = cases(~strcmp({cases.beta_tag}, 'b3D'));
if isempty(sel), sel = 1:numel(cases); end

%% --- Run --------------------------------------------------------------
t_all = tic;
for ic = sel
    c = cases(ic);
    name = fullfile('Sens2D_V5_force', c.name);
    run_dir = fullfile(test_root, 'results', name);
    fprintf('\n#################################################\n');
    fprintf('  case %d: %s  (k_mult %g, beta %.2e, %g g)\n', ic, c.name, c.k_mult, c.beta, c.impulse_g);
    fprintf('#################################################\n');
    if ~exist(run_dir, 'dir'), mkdir(run_dir); end
    save(fullfile(run_dir, 'case_info.mat'), 'c', 'h_fom', 'h_rom', 'phi', 'n_cc', 'tmax');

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

    p1 = base;
    p1.h_int = h_fom;
    p1.contact_force_dt = h_fom;
    p1.run = struct('FOM', 1, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
    p1.interface_reduction = struct('enabled', 0);
    run_pass(test_root, p1, [c.name ' pass 1 FOM']);

    p2 = base;
    p2.h_int = h_rom;
    p2.contact_force_dt = h_rom;
    p2.array_ccModes = n_cc;
    p2.run = struct('FOM', 0, 'MT', 1, 'MC', 0, 'CB', 0, 'Rubin', 1, 'MCB', 0, 'MN', 0);
    p2.interface_reduction = struct('enabled', 1, 'mode', 'global', 'equal_per_face', false, ...
        'refine', false, 'skip_baseline', false, 'static_correction', false);
    run_pass(test_root, p2, [c.name ' pass 2 MT, Rubin, IR']);

    p3 = p2;
    p3.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 1, 'MCB', 0, 'MN', 0);
    p3.interface_reduction.skip_baseline = true;
    p3.interface_reduction.static_correction = true;
    run_pass(test_root, p3, [c.name ' pass 3 IR+SC']);
    fprintf('\n[sensforce] %s done\n', c.name);
end
fprintf('\nSensitivity force worker complete in %.1f h\n', toc(t_all) / 3600);

%% =====================================================================
function ok = run_pass(test_root, ovr, label)
    t0 = tic;
    try
        call_main(fullfile(test_root, 'test_04_main.m'), ovr);
        ok = true;
        fprintf('\n[sensforce] %s done in %.1f min\n', label, toc(t0) / 60);
    catch ME
        ok = false;
        fprintf(2, '\n[sensforce] %s FAILED after %.1f min: %s\n', label, toc(t0) / 60, ME.message);
        for k = 1:numel(ME.stack)
            fprintf(2, '    %s (line %d)\n', ME.stack(k).name, ME.stack(k).line);
        end
    end
end

function call_main(main_file, cfg_override) %#ok<INUSD>
    run(main_file);
end
