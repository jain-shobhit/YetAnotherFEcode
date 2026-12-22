%COMPARE_ROMS_3D Every reduced model on the 3D accelerometer, side by side.
%
% Same structure and shock as shock_rubin_3d.m (case U: 3e5 g along +z,
% eight stoppers). Runs MT, MC, CB, Rubin, Rubin-IR and Rubin-IR-SC with
% the same number of modes and saves each run in examples/results: overlay
% them with plot_results.m.
%
% The full model is the right reference, but on this mesh it costs about
% 0.4 s per step (hours for a few us), so it is off by default and Rubin
% takes its place.
%
% UNITS: mesh in um, E in MPa, rho in kg/um^3: displacements in um, forces
% in uN, times in s.

clear; close all; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));  setup();

runFOM = false;          % true: full model as reference (hours)
m      = 200;            % normal modes of every reduced model
nL     = 64;             % CC modes of the interface reductions
h      = 0.25e-9;        % time step
tEnd   = 8e-6;           % impacts at about 3.3 and 7 us
dtOut  = 1e-8;

% --- Structure, walls, load -------------------------------------------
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
model.setRayleighDamping([5 200], [7e3 5e7]);

contact = shocktest.ContactSet(model, walls, 'Stiffness', 5e6);   % N/m per node
shock   = shocktest.ShockLoad(3e5 * 9.81e6, [0 0 1], 1e-6);
solver  = shocktest.solver.GeneralizedAlpha(h, 'RhoInf', 0.6);

% --- Reduced models ---------------------------------------------------
rubin = shocktest.rom.Rubin(model, contact, m);
roms = {
    rubin,                                                        'Rubin'
    shocktest.rom.ModalTruncation(model, m),                      'MT'
    shocktest.rom.MilmanChu(model, contact, m),                   'MC'
    shocktest.rom.CraigBampton(model, contact, m),                'CB'
    shocktest.rom.InterfaceReduction(rubin, nL),                  'Rubin-IR'
    shocktest.rom.InterfaceReduction(rubin, nL, 'StaticCorrection', true), 'Rubin-IR-SC'
    };
if runFOM, roms = [{model, 'FOM'}; roms]; end

% --- Runs -------------------------------------------------------------
for i = 1:size(roms, 1)
    sim = shocktest.Simulation(roms{i, 1}, contact, shock, solver, 'Label', roms{i, 2});
    res = sim.run(tEnd, dtOut, 'ForceStep', h);
    res.save(fullfile(here, 'results', ['compare_3d_' roms{i, 2} '.mat']));
end
