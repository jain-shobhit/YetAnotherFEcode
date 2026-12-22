%SHOCK_2D_FOM Full-order shock test of the 2D benchmark with four bumpstops.
%
% Half-sine shock along x: the proof mass lands flat on the wall R at 2.9 us.
% Reference for shock_2d_rom.m, which runs the same case with a reduced model.
% Runtime on a laptop: about 13 min.
%
% UNITS: SI (the mesh is in metres).

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));  setup();

% --- Structure --------------------------------------------------------
model = shocktest.Model(fullfile(here, 'mesh', 'DummyStructureAbaqus_V5.inp'), 'TRI3', ...
    'E', 165e9, 'nu', 0.25, 'rho', 2330, 'Thickness', 10e-6);
model.clamp('BottomFixed', 'TopFixed');
model.assemble();
model.setRayleighDamping([1000 10.6125], [5e3 1e8]);    % Q = 1000 at 5 kHz, 10.6 at 100 MHz

% --- Walls ------------------------------------------------------------
walls = [shocktest.ContactInterface('T', [0  1], 'Gap', 5.0e-6), ...
         shocktest.ContactInterface('B', [0 -1], 'Gap', 1.5e-6), ...
         shocktest.ContactInterface('L', [-1 0], 'Gap', 5.0e-6), ...
         shocktest.ContactInterface('R', [1  0], 'Gap', 1.5e-6)];
contact = shocktest.ContactSet(model, walls, 'Stiffness', 1.61e8);    % N/m per node

% --- Load and integrator ----------------------------------------------
shock  = shocktest.ShockLoad(1e5 * 9.81, [1 0], 1e-6);       % 1e5 g along x, 1 us half-sine
solver = shocktest.solver.GeneralizedAlpha(0.25e-9, 'RhoInf', 0.6);

% --- Run --------------------------------------------------------------
sim = shocktest.Simulation(model, contact, shock, solver, 'Label', 'FOM');
res = sim.run(6e-6, 1e-8, 'ForceStep', 0.25e-9);         % force at every step
res.save(fullfile(here, 'results', 'fom_2d.mat'));       % to plot it: plot_results.m
