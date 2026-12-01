%% TEST_05_OFFLINEF  Offline time of MT, RM, IR and IR-SC on the fine mesh (case F)
% =====================================================================
%  Same measurement as test_05_offline, for F only, with the configuration of
%  test_05_campaignFine written here instead of read from run_config.mat.
%  Every method is timed in the same session:
%    MT     eigs, sort, mass normalisation, reduced matrices, contact operator
%           (no Gram-Schmidt)
%    RM     RomRubin.build without the cond() printout, reduced matrices,
%           contact operator
%    IR     RM + Guyan pencil + interface_reduction + contact operator
%    IR-SC  same as IR with the static correction, plus its compliance on the
%           contact constraints
%
%  Save it in Thesis/test_05_Accelerometer3D (it needs ../Src and mesh/) and run
%  it on an otherwise idle machine:
%     matlab -batch "run('test_05_offlineF.m')"
%
%  Prints the times and writes offline_times_F.mat next to this file.
% =====================================================================
clear; clc;

test_root = fileparts(mfilename('fullpath'));
if ~isfolder(fullfile(test_root, 'mesh')), test_root = pwd; end   % run from an unsaved editor
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
if ~exist('KirchoffMaterial', 'class')
    run(fullfile(test_root, '..', '..', 'startup.m'));
end
cd(test_root);

%% --- Configuration (as in test_05_campaignFine) -------------------------------
cfg.mesh_file    = 'Accel3D_V1_F.mat';
cfg.element_type = 'WED15';
cfg.E   = 168e3;      % [MPa]
cfg.nu  = 0.23;
cfg.rho = 2.33e-15;   % [kg/um^3]

z_top = 30.3; z_bot = 0.0; z_anc = [52.3, -2.18]; tol = 1e-3;
tab = { 'A', [-202.875 -172.875], [-115.000 -105.000]
        'B', [ 172.875  202.875], [-115.000 -105.000]
        'C', [-151.350 -121.350], [ 139.825  149.825]
        'D', [ 162.875  192.875], [ 139.825  149.825] };
box = @(x, y, z) [x(1)-tol x(2)+tol; y(1)-tol y(2)+tol; z-tol z+tol];
for it = 1:size(tab, 1)
    cfg.node_sets.(['stop_' tab{it,1} '_top']) = struct('box', box(tab{it,2}, tab{it,3}, z_top));
    cfg.node_sets.(['stop_' tab{it,1} '_bot']) = struct('box', box(tab{it,2}, tab{it,3}, z_bot));
end
cfg.node_sets.anchor = [struct('box', [-inf inf; -inf inf; z_anc(1)-tol z_anc(1)+tol]), ...
                        struct('box', [-inf inf; -inf inf; z_anc(2)-tol z_anc(2)+tol])];
cfg.bc_sets = {'anchor'};

k = 0;
for it = 1:size(tab, 1)
    for face = {'top', [0 0 1], 4.0; 'bot', [0 0 -1], 2.0}'
        k = k + 1;
        cfg.interfaces(k).set    = ['stop_' tab{it,1} '_' face{1}];
        cfg.interfaces(k).normal = face{2};
        cfg.interfaces(k).gap    = face{3};
        cfg.interfaces(k).dofs   = 'normal';
    end
end

cfg.Q_freq        = [7e3, 50e6];
cfg.array_QFactor = [5, 200];

m   = 500;         % retained modes, as in the cost table
n_L = [22 87];     % CC modes of the IR rows of the cost table

%% --- Model -------------------------------------------------------------------
Struct = FeStructure();
Struct.mesh_file    = cfg.mesh_file;
Struct.element_type = cfg.element_type;
Struct.E            = cfg.E;
Struct.nu           = cfg.nu;
Struct.rho          = cfg.rho;
Struct.set_specs    = cfg.node_sets;
Struct.bc_sets      = cfg.bc_sets;
Struct.build();
Struct.compute_rayleigh_damping(cfg.array_QFactor(1), cfg.array_QFactor(2), cfg.Q_freq);
contact = build_interfaces(Struct, cfg);

%% --- MT: same steps as RomMC.build and build_rom, without gram_schmidt -------
t0 = tic;
Mc = Struct.AssemblyObj.constrain_matrix(Struct.M);
Kc = Struct.AssemblyObj.constrain_matrix(Struct.K);
[Phi_c, D] = eigs(Kc, Mc, m, 'smallestabs');
[~, sort_idx] = sort(diag(D));
Phi_c = Phi_c(:, sort_idx);
for i = 1:size(Phi_c, 2)
    Phi_c(:, i) = Phi_c(:, i) / sqrt(Phi_c(:, i)' * Mc * Phi_c(:, i));
end
P = Struct.AssemblyObj.unconstrain_vector(Phi_c);
Pc = zeros(size(Phi_c));
for ic = 1:size(Pc, 2)
    Pc(:, ic) = Struct.AssemblyObj.constrain_vector(P(:, ic));
end
Mr = P' * Struct.M * P;  Kr = P' * Struct.K * P;  Cr = P' * Struct.C * P;
Mr = (Mr + Mr') / 2;     Kr = (Kr + Kr') / 2;     Cr = (Cr + Cr') / 2; %#ok<NASGU>
t1 = tic;
N_run = reduced_contact_operator(contact.N, Pc, [], 0, []); %#ok<NASGU>
op_mt = toc(t1);
t_mt = toc(t0);
orth_err = max(abs(Mr - eye(m)), [], 'all');
clear Mc Kc Phi_c D P Pc Mr Kr Cr
fprintf('RESULT MT done: %.1f s\n', t_mt);

%% --- RM: the code used by the runs, without the conditioning printout ---------
t0 = tic;
rom = RomRubin(Struct, m, contact.dofs);
rom.reportConditioning = false;
rom.build();
[Mr, Kr, Cr] = rom.get_reduced_matrices();
t1 = tic;
N_run = reduced_contact_operator(contact.N, rom.Pc, rom, 0, []); %#ok<NASGU>
op_rm = toc(t1);
t_rm = toc(t0);
fprintf('RESULT RM done: %.1f s\n', t_rm);

%% --- Guyan pencil, shared by all n_L ------------------------------------------
t0 = tic;
[Kbb, Mbb] = guyan_interface_pencil(Struct, contact.dofs);
t_guyan = toc(t0);
fprintf('RESULT Guyan done: %.1f s\n', t_guyan);

%% --- Interface reduction, same arguments as run_rom_sweep ---------------------
t_ir = nan(size(n_L));  op_ir = t_ir;
t_sc = nan(size(n_L));  op_sc = t_sc;
for j = 1:numel(n_L)
    [t_ir(j), op_ir(j)] = ir_time(Mr, Kr, Cr, rom, contact, Kbb, Mbb, n_L(j), false);
    [t_sc(j), op_sc(j)] = ir_time(Mr, Kr, Cr, rom, contact, Kbb, Mbb, n_L(j), true);
end

%% --- Report -------------------------------------------------------------------
host = strtrim(getenv('COMPUTERNAME'));
fprintf('\nF, m = %d, n_b = %d, on %s\n', m, contact.n_bnd, host);
fprintf('RESULT %-22s %10.1f s\n', 'MT', t_mt);
fprintf('RESULT %-22s %10.1f s\n', 'RM', t_rm);
for j = 1:numel(n_L)
    fprintf('RESULT %-22s %10.1f s\n', sprintf('IR, n_L = %d', n_L(j)), t_rm + t_guyan + t_ir(j));
    fprintf('RESULT %-22s %10.1f s\n', sprintf('IR-SC, n_L = %d', n_L(j)), t_rm + t_guyan + t_sc(j));
end
fprintf('RESULT Guyan pencil %.1f s | reduction alone, IR %s s, IR-SC %s s | max |P''*M*P - I| %.2e\n', ...
    t_guyan, mat2str(round(t_ir, 1)), mat2str(round(t_sc, 1)), orth_err);
% Contact operator and compliance alone: the part that the saved runs counted
% in the online time instead.
fprintf('RESULT contact operator alone: MT %.1f s, RM %.1f s, IR %s s, IR-SC %s s\n', ...
    op_mt, op_rm, mat2str(round(op_ir, 1)), mat2str(round(op_sc, 1)));
save(fullfile(test_root, 'offline_times_F.mat'), 't_mt', 't_rm', 't_guyan', 't_ir', 't_sc', ...
    'op_mt', 'op_rm', 'op_ir', 'op_sc', 'n_L', 'm', 'orth_err', 'host');

%% =====================================================================
function [t, t_op] = ir_time(Mr, Kr, Cr, rom, contact, Kbb, Mbb, n_L, static_correction)
% Time of apply_interface_reduction in run_rom_sweep, 'global' mode, plus the
% contact operator and the compliance of the reduced model.
    t0 = tic;
    A = rom.Pc(contact.dofs, 1:rom.n_bnd);
    pencil = struct('K', A' * Kbb * A, 'M', A' * Mbb * A);
    [~, ~, ~, ~, info] = interface_reduction(Mr, Kr, Cr, rom.n_bnd, n_L, 'global', ...
        contact.blocks, pencil, static_correction, [], false);
    t1 = tic;
    [~, ~] = reduced_contact_operator(contact.N, rom.Pc, rom, n_L, info);
    t_op = toc(t1);
    t = toc(t0);
end
