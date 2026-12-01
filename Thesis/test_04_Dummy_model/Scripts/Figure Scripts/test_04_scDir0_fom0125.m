%% =====================================================================
%  FOM AT 0.125 ns FOR THE 0 DEG, beta 1.6e-11 s CASE OF test_04_scDir0
%
%  In test_04_scDir0 the full-interface Rubin (phi 200, h = 0.125 ns) is 13.7 %
%  away from the FOM (h = 0.25 ns) over the first 12 us, against 0.32 % at
%  beta 1.5e-10 and 0.02 % at 1e-9: at this damping the 0.25 ns FOM may not be
%  converged on the flat impact. This runs the same FOM at h = 0.125 ns, to be
%  compared with the 0.25 ns one and with the ROMs of results/SCdir0_V5_b16_30us.
%
%    matlab -batch "run('test_04_scDir0_fom0125.m')"
%
%  Output: results/SCdir0_V5_b16_30us_fom0125/
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);
addpath(test_root);

t0 = tic;
ovr = struct();
ovr.mesh_file     = 'DummyStructureAbaqus_V5.inp';
ovr.impulse_dir   = [1 0];
ovr.Q_freq        = [5e3 1e9];
ovr.array_QFactor = [1000 10];
ovr.tmax          = 30e-6;
ovr.array_linModes = 200;
ovr.h_int         = 0.125e-9;
ovr.run_dir_name  = 'SCdir0_V5_b16_30us_fom0125';
ovr.run = struct('FOM', 1, 'MT', 0, 'MC', 0, 'CB', 0, 'Rubin', 0, 'MCB', 0, 'MN', 0);
ovr.interface_reduction = struct('enabled', 0);
try
    call_main(fullfile(test_root, 'test_04_main.m'), ovr);
    fprintf('\n[scdir0] FOM 0.125 ns done in %.1f min\n', toc(t0) / 60);
catch ME
    fprintf(2, '\n[scdir0] FOM 0.125 ns FAILED after %.1f min: %s\n', toc(t0) / 60, ME.message);
end
fprintf('\nWorker complete\n');

function call_main(main_file, cfg_override) %#ok<INUSD>
    run(main_file);
end
