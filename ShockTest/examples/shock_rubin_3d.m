%SHOCK_RUBIN_3D Rubin ROM of the 3D accelerometer against its eight stoppers.
%
% Coarse mesh of the thesis (Accel3D_V1, WED15) and its case U: 3e5 g
% half-sine along +z. Four tabs stop the proof mass on both faces: the upper
% face (z = 30.3) along +z with a 4 um gap, the lower one (z = 0) along -z
% with 2 um.
%
% UNITS: the mesh is in um. With E in MPa and rho in kg/um^3, K comes out in
% N/m and M in kg, so times are in s and frequencies in Hz, while
% displacements are in um and forces in uN. Gravity is therefore 9.81e6 um/s^2.
% The result is saved in examples/results: plot it with plot_results.m.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));  setup();

% --- Structure --------------------------------------------------------
model = shocktest.Model(fullfile(here, 'mesh', 'Accel3D_V1.mat'), 'WED15', ...
    'E', 168e3, 'nu', 0.23, 'rho', 2.33e-15);

% Node sets stop_A_top ... stop_D_bot and anchor come with the mesh
% (see mesh/make_node_sets_3d.m)
walls = shocktest.ContactInterface.empty;
for tab = 'ABCD'                                           % wall normal and gap of the two faces
    walls(end+1) = shocktest.ContactInterface(['stop_' tab '_top'], [0 0  1], 'Gap', 4.0); %#ok<SAGROW>
    walls(end+1) = shocktest.ContactInterface(['stop_' tab '_bot'], [0 0 -1], 'Gap', 2.0); %#ok<SAGROW>
end

model.clamp('anchor');
model.assemble();
model.setRayleighDamping([5 200], [7e3 5e7]);     % Q = 5 at 7 kHz, 200 at 50 MHz

contact = shocktest.ContactSet(model, walls, 'Stiffness', 5e6);   % N/m per node

% --- Reduced model ----------------------------------------------------
rom = shocktest.rom.Rubin(model, contact, 200);     % 232 interface DOFs + 200 modes

% --- Load and integrator ----------------------------------------------
shock  = shocktest.ShockLoad(3e5 * 9.81e6, [0 0 1], 1e-6);   % 3e5 g, 1 us half-sine
solver = shocktest.solver.GeneralizedAlpha(0.25e-9, 'RhoInf', 0.6);

% --- Run --------------------------------------------------------------
sim = shocktest.Simulation(rom, contact, shock, solver, 'Label', 'Rubin m = 200');
res = sim.run(10e-6, 1e-8, 'ForceStep', 0.25e-9);  % first impact at ~3.3 us; force at every step
res.save(fullfile(here, 'results', 'rubin_3d.mat'));   % to plot it: plot_results.m
