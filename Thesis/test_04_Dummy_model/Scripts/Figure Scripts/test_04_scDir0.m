%% =====================================================================
%  STATIC CORRECTION vs DAMPING AT 0 DEG - 2D benchmark V5, k_mult 10, 1e5 g
%
%  The sensitivity campaign (test_04_sensitivity) is at 45 deg, where IR+SC
%  loses its advantage over IR as beta grows. This repeats the comparison for
%  the 0 deg shock (flat impact of the whole face R) at the two damping values
%  that do not exist at 0 deg with the corrected IR+SC displacements:
%  beta 1.6e-11 s and 1e-9 s (beta 1.5e-10 s is THESIS/Campaign2D_B15F_V5_dir000_h0125).
%
%  Same recipe as the sensitivity campaign: FOM at h = 0.25 ns, ROMs at
%  h = 0.125 ns (the ROMs are not converged at 0.25 ns on this impact), Rubin
%  phi 200, IR and IR+SC at n_L = 8, 16, 32 (where the correction matters), force
%  sampled at every step (needed by the SC displacement). 30 us.
%
%  One MATLAB per damping value, in parallel:
%
%    matlab -batch "beta_select = 1; run('test_04_scDir0.m')"    % 1.6e-11
%    matlab -batch "beta_select = 2; run('test_04_scDir0.m')"    % 1e-9
%
%  Output: results/SCdir0_V5_<beta tag>_30us/
% =====================================================================
if exist('beta_select', 'var'), sel = beta_select; else, sel = [1 2]; end
clearvars -except sel; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);
addpath(test_root);

phi    = 200;
cc_list = [8, 16, 32];
tmax   = 30e-6;
h_fom  = 0.25e-9;
h_rom  = 0.125e-9;
% tag, Q anchors as in sens_case_table
laws = struct('tag', {'b16', 'b1000'}, 'Q_freq', {[5e3 1e9], [5e3 1e8]}, 'Q', {[1000 10], [1000 1.5916]});

t_all = tic;
for ib = sel
    L = laws(ib);
    name = sprintf('SCdir0_V5_%s_30us', L.tag);
    fprintf('\n#################################################\n  %s\n#################################################\n', name);
    base = struct();
    base.mesh_file     = 'DummyStructureAbaqus_V5.inp';
    base.impulse_dir   = [1 0];
    base.Q_freq        = L.Q_freq;
    base.array_QFactor = L.Q;
    base.tmax          = tmax;
    base.array_linModes = phi;
    base.run_dir_name  = name;                        % results/<name>

    % FOM at the cheap step
    p1 = base;
    p1.h_int = h_fom;
    p1.run = struct('FOM', 1, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
    p1.interface_reduction = struct('enabled', 0);
    run_pass(test_root, p1, [name ' FOM']);

    % Rubin (full interface) and Rubin IR at the fine step
    p2 = base;
    p2.h_int = h_rom;
    p2.contact_force_dt = h_rom;
    p2.array_ccModes = cc_list;
    p2.run = struct('FOM', 0, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 1, 'MCB', 0, 'MN', 0);
    p2.interface_reduction = struct('enabled', 1, 'mode', 'global', 'equal_per_face', false, ...
        'refine', false, 'skip_baseline', false, 'static_correction', false);
    run_pass(test_root, p2, [name ' Rubin, IR']);

    % Rubin IR+SC
    p3 = p2;
    p3.interface_reduction.skip_baseline = true;
    p3.interface_reduction.static_correction = true;
    run_pass(test_root, p3, [name ' IR+SC']);
    fprintf('\n[scdir0] %s done\n', name);
end
fprintf('\nWorker complete in %.1f h\n', toc(t_all) / 3600);

%% =====================================================================
function run_pass(test_root, ovr, label)
    t0 = tic;
    try
        call_main(fullfile(test_root, 'test_04_main.m'), ovr);
        fprintf('\n[scdir0] %s done in %.1f min\n', label, toc(t0) / 60);
    catch ME
        fprintf(2, '\n[scdir0] %s FAILED after %.1f min: %s\n', label, toc(t0) / 60, ME.message);
        for k = 1:numel(ME.stack)
            fprintf(2, '    %s (line %d)\n', ME.stack(k).name, ME.stack(k).line);
        end
    end
end

function call_main(main_file, cfg_override) %#ok<INUSD>
    run(main_file);
end
