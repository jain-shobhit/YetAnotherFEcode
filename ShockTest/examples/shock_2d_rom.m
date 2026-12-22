%SHOCK_2D_ROM The case of shock_2d_fom.m with a reduced model (RM-IR-SC).
%
% Rubin basis, interface reduction to a few CC modes and static correction.
% The time step is half the one of the FOM, which the stiff contact of this
% model needs.
% Runtime on a laptop: about 20 s. Against the FOM: total impulse on R within
% 0.2 %, nodal impulses within 10 % (as in the thesis for this flat landing).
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

% --- Reduced model ----------------------------------------------------
rubin = shocktest.rom.Rubin(model, contact, 200);                         % 200 normal modes
rom   = shocktest.rom.InterfaceReduction(rubin, 16, 'StaticCorrection', true);   % 16 CC modes

% --- Load and integrator ----------------------------------------------
shock  = shocktest.ShockLoad(1e5 * 9.81, [1 0], 1e-6);       % 1e5 g along x, 1 us half-sine
solver = shocktest.solver.GeneralizedAlpha(0.125e-9, 'RhoInf', 0.6);

% --- Run --------------------------------------------------------------
sim = shocktest.Simulation(rom, contact, shock, solver, 'Label', 'RM-IR-SC m = 200, nL = 16');
res = sim.run(6e-6, 1e-8, 'ForceStep', 0.125e-9);         % force at every step
res.save(fullfile(here, 'results', 'rom_2d.mat'));       % to plot it: plot_results.m
