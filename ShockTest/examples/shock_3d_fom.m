%SHOCK_3D_FOM Full-order shock test of the 3D accelerometer, eight stoppers.
%
% Coarse mesh (Accel3D_V1, WED15) and case D of the thesis: 1e6 g half-sine
% along -z. Within 2 us all four bottom stoppers are hit. Reference for shock_3d_rom.m,
% which runs the same case with a reduced model.
% Runtime on a laptop: about 1 h (0.42 s per step, 8000 steps).
%
% UNITS: mesh in um, E in MPa, rho in kg/um^3: displacements in um, forces
% in uN, times in s.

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

% --- Load and integrator ----------------------------------------------
shock  = shocktest.ShockLoad(1e6 * 9.81e6, [0 0 -1], 1e-6);  % 1e6 g, 1 us half-sine
solver = shocktest.solver.GeneralizedAlpha(0.25e-9, 'RhoInf', 0.6);

% --- Run --------------------------------------------------------------
sim = shocktest.Simulation(model, contact, shock, solver, 'Label', 'FOM');
res = sim.run(2e-6, 1e-8, 'ForceStep', 0.25e-9);       % force at every step
res.save(fullfile(here, 'results', 'fom_3d.mat'));     % to plot it: plot_results.m
