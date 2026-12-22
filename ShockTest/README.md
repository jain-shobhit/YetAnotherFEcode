# ShockTest

Transient shock simulation of linear structures against rigid, frictionless
walls (penalty contact), full order or reduced. Built on the YaFEc finite
element engine (`../src`).

## Quick start

```matlab
addpath('ShockTest');  setup();
run('ShockTest/examples/shock_rubin_3d.m')   % 3D accelerometer, Rubin ROM
run('ShockTest/examples/plot_results.m')     % draws a saved run
```

| Example | Structure | Model | Time (laptop) |
|---|---|---|---|
| `shock_2d_fom.m` | 2D benchmark, 1e5 g along x | full order | 13 min |
| `shock_2d_rom.m` | same case | RM-IR-SC, m = 200, nL = 16 | 20 s |
| `shock_3d_fom.m` | 3D accelerometer, coarse mesh, 1e6 g along -z | full order | 1 h |
| `shock_3d_rom.m` | same case | RM-IR-SC, m = 1000, nL = 64 | 3 min |
| `shock_rubin_3d.m` | 3D accelerometer, coarse mesh, 3e5 g along +z | Rubin, m = 200 | 1.5 min |
| `compare_roms_3d.m` | same case | every reduced model | 6 min |
| `shock_rubin_ir_sc_3d_fine.m` | 3D accelerometer, fine mesh, 1e6 g along +z | RM-IR-SC, m = 500, nL = 87 | 21 min, 11 GB |

To see a ROM over its FOM, list both files in `plot_results.m`, for example
`files = {'fom_2d.mat', 'rom_2d.mat'}`.

`docs/ShockTest_user_guide.pptx` presents this folder and explains
`shock_3d_rom.m` line by line.

## Node sets

Contact faces and anchors are node sets stored with the mesh: an Abaqus `.inp`
brings its own; a `.mat` holds `nodes`, `elements` and the struct `nodeSets`
(set name -> node IDs). `examples/mesh/make_node_sets_3d.m` finds them by
coordinates and adds them to the 3D meshes. Run it again whenever a mesh is
regenerated or replaced, because node IDs hold for one mesh only. Direction and
gap of each stopper stay in the shock script. Check the sets with
`model.plotNodeSets()`.

## Structure

| Class | Role |
|---|---|
| `shocktest.Model` | mesh import (.inp / .mat), node sets, clamps, M/K/C, modes |
| `shocktest.ContactInterface` | one wall: node set, normal, gap or wall point |
| `shocktest.ContactSet` | contact operator `N`, gaps, penalty stiffness of each node (`'Stiffness', k` in N/m) |
| `shocktest.PenaltyContact` | penalty law, optional compliance (static correction) |
| `shocktest.ShockLoad` | half-sine base acceleration |
| `shocktest.rom.ReducedModel` | Galerkin reduction `u = P*q`, used by `Simulation` like a `Model` |
| `shocktest.rom.ModalTruncation` | MT: lowest normal modes |
| `shocktest.rom.MilmanChu` | MC: modes + one static vector per contact DOF |
| `shocktest.rom.CraigBampton` | CB: fixed-interface CMS on the contact DOFs |
| `shocktest.rom.Rubin` | RM: free-interface CMS on the contact DOFs |
| `shocktest.rom.InterfaceReduction` | IR / IR+SC: CC modes of a CB or Rubin interface, optional static correction |
| `shocktest.solver.GeneralizedAlpha` | fixed-step integrator |
| `shocktest.Simulation` | ties the pieces together, returns a `Result` |
| `shocktest.Result` | contact-node displacements, forces, penetrations |

Conventions: matrices on the free DOFs; penetration `p = N*u - gap`, positive
inside the wall; gaps always positive, wall direction in the rows of `N`.

Solvers print their progress (simulated time, wall time, estimated time left,
Newton iterations, constraints in contact) every 10 % of the run; set
`'ProgressStep', 0.05` for finer lines or `'Verbose', false` to silence them.

## Reduced models

```matlab
mt  = shocktest.rom.ModalTruncation(model, 200);
mc  = shocktest.rom.MilmanChu(model, contact, 200);
cb  = shocktest.rom.CraigBampton(model, contact, 200);
rm  = shocktest.rom.Rubin(model, contact, 200);
ir  = shocktest.rom.InterfaceReduction(rm, 64);                          % IR
sc  = shocktest.rom.InterfaceReduction(rm, 64, 'StaticCorrection', true); % IR+SC
res = shocktest.Simulation(sc, contact, shock, solver).run(tEnd, dtOut);
```

The damping is always given as two quality factors and the two frequencies [Hz]
at which they hold: `model.setRayleighDamping([Q1 Q2], [f1 f2])`.

Build the reduced models after `setRayleighDamping`: the damping is projected
then. What `InterfaceReduction` needs from its CB/Rubin model is computed once
and reused by every reduction of it.

`CraigBampton` and `Rubin` compute their normal modes only; the full basis
(`nBnd + nModes` dense columns) is built when that model itself is simulated. An
`InterfaceReduction` of it computes just the `nL + nModes` columns it keeps, so
IR and IR+SC run on fine interfaces where the full basis does not fit in memory.

## Plotting results

The examples save their run in `examples/results` (`res.save(file)`). Set the
choices at the top of `examples/plot_results.m` (files, stopper, node, map) and
run it. It draws the displacement of a node and the total force in time, and
where the force acts on the stopper, as nodal impulse or at one instant.
Several runs with the same mesh and stoppers are overlaid.

## Tests

Each script runs the same case with the thesis code (`Thesis/Src`, tag
`thesis-snapshot-2026-11-09`) and with ShockTest:

- `tests/regression_fom_2d.m`: full-order 2D benchmark, bit-identical;
- `tests/regression_rom_3d.m`: MT, MC, CB, Rubin, Rubin-IR, Rubin-IR-SC and
  CB-IR-SC on the 3D accelerometer through the first impacts. CB and Rubin are
  bit-identical; the others agree to round-off, because they reach the same
  reduced space with the operations in a different order.
  `SHOCKTEST_CASES=MT,MC` runs a subset.
