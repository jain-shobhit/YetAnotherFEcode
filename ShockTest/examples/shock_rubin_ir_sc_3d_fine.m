%SHOCK_RUBIN_IR_SC_3D_FINE Rubin + interface reduction + static correction, fine 3D mesh.
%
% UNITS: mesh in um, E in MPa, rho in kg/um^3: displacements in um, forces
% in uN, times in s.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));  setup();

m     = 500;             % free-interface normal modes
nL    = 87;              % CC modes 
h     = 0.125e-9;        % time step
tEnd  = 5e-6;            % duration
dtOut = 1e-8;

% --- Structure --------------------------------------------------------
model = shocktest.Model(fullfile(here, 'mesh', 'Accel3D_V1_F.mat'), 'WED15', ...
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

contact = shocktest.ContactSet(model, walls, 'Stiffness', 1.03e6);   % N/m per node

% --- Reduced model: 87 CC + 500 normal modes --------------------------
rubin = shocktest.rom.Rubin(model, contact, m);
rom   = shocktest.rom.InterfaceReduction(rubin, nL, 'StaticCorrection', true);

% --- Load, integrator, run --------------------------------------------
shock  = shocktest.ShockLoad(1e6 * 9.81e6, [0 0 1], 1e-6);   % 1e6 g, 1 us half-sine
solver = shocktest.solver.GeneralizedAlpha(h, 'RhoInf', 0.6);

label = sprintf('Rubin-IR-SC m = %d, nL = %d (fine)', m, nL);
sim = shocktest.Simulation(rom, contact, shock, solver, 'Label', label);
res = sim.run(tEnd, dtOut, 'ForceStep', h);        % force at every step

% --- Save -------------------------------------------------------------
res.save(fullfile(here, 'results', sprintf('rubin_ir_sc_fine_m%d_nL%d.mat', m, nL)));
