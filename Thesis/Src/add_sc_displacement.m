function add_sc_displacement(run_dir)
%ADD_SC_DISPLACEMENT Put the static-correction deflection into saved IR+SC runs.
%
%   ADD_SC_DISPLACEMENT(run_dir)
%
% Results written before the static-correction displacement was added to
% run_rom_sweep carry, for the IR+SC models, only the retained CC modes in
% y_contact: the contact nodes look p_ROM inside the wall instead of f/k. This
% rebuilds the same residual flexibility from the folder's own configuration
% (same mesh, interfaces, phi, n_cc and pencil, so the same matrix bit for
% bit) and adds sc_displacement to the saved history, using the contact force
% stored in the file, which is sampled at the output instants.
%
% Every ROM_*IRGSC*.mat in run_dir that does not have ir_info.sc_displacement
% is updated in place. The previous history is kept in the same file as
% y_contact_no_sc, so the change can be undone. Checked on every file: on the
% active samples normal - gap must equal pen = f/k.
%
% See also SC_DISPLACEMENT, INTERFACE_REDUCTION, RUN_ROM_SWEEP.

    files = dir(fullfile(run_dir, 'ROM_*IRGSC*.mat'));
    todo = false(size(files));
    for k = 1:numel(files)
        info = whos('-file', fullfile(run_dir, files(k).name));
        S = load(fullfile(run_dir, files(k).name), 'ir_info');
        todo(k) = ~(isfield(S.ir_info, 'sc_displacement') && S.ir_info.sc_displacement) && ...
                  any(strcmp({info.name}, 'contact_force'));
    end
    files = files(todo);
    fprintf('%s: %d IR+SC files to update\n', run_dir, numel(files));
    if isempty(files), return; end

    R = load(fullfile(run_dir, 'run_config.mat'));
    cfg = R.cfg;
    Struct = FeStructure();
    Struct.mesh_file = cfg.mesh_file; Struct.element_type = cfg.element_type;
    for f = {'E', 'nu', 'rho', 'thickness'}
        if isfield(cfg, f{1}), Struct.(f{1}) = cfg.(f{1}); end
    end
    if isfield(cfg, 'node_sets'), Struct.set_specs = cfg.node_sets; end
    if isfield(cfg, 'bc_sets'),   Struct.bc_sets = cfg.bc_sets; end
    Struct.build();
    if isfield(cfg, 'local_contact_frames') && cfg.local_contact_frames
        Struct.set_contact_frames(cfg.interfaces);
    end
    contact = build_interfaces(Struct, cfg);
    % the 2D legacy fields, as test_04_main writes them
    if iscell(cfg.interfaces)
        for i = 1:size(cfg.interfaces, 1)
            contact.Interfaces.(cfg.interfaces{i, 1}).dir = cfg.interfaces{i, 2};
            contact.Interfaces.(cfg.interfaces{i, 1}).gap = cfg.interfaces{i, 3};
        end
    end
    labels = fieldnames(contact.Interfaces)';
    [Kbb, Mbb] = guyan_interface_pencil(Struct, contact.dofs);

    phis = zeros(size(files));
    for k = 1:numel(files)
        tk = regexp(files(k).name, 'Phi(\d+)', 'tokens', 'once'); phis(k) = str2double(tk{1});
    end
    % Modes extracted exactly as the run did (stage C asks for phi* alone), so
    % the basis is the run's and not a slice of a larger eigensolution.
    [phis, o] = sort(phis); files = files(o);
    phi_done = -1;

    for k = 1:numel(files)
        if phis(k) ~= phi_done
            Struct.compute_eigenmodes(phis(k));
            % C does not enter R_res, but the ROM classes project it; same
            % Rayleigh pair as the run
            [Q_pairs, f_anchor] = damping_spec(cfg);
            Struct.compute_rayleigh_damping(Q_pairs(1, 1), Q_pairs(2, 1), f_anchor);
            phi_done = phis(k);
        end
        fname = fullfile(run_dir, files(k).name);
        D = load(fname, 'y_contact', 'contact_force', 'n_cc', 'ir_info', 'model', 't', 'k_mult');
        [rom, Pc, Mr, Kr, Cr] = build_rom(Struct, D.model, phis(k), contact, ...
            contact.k_base * D.k_mult, []);
        A = Pc(contact.dofs, 1:rom.n_bnd);
        pencil = struct('K', A' * Kbb * A, 'M', A' * Mbb * A);
        [~, ~, ~, ~, info] = interface_reduction(Mr, Kr, Cr, rom.n_bnd, D.n_cc, ...
            D.ir_info.mode, contact.blocks, pencil, true, [], false);
        % same subspace as the run: the retained CC frequencies must match
        if isfield(D.ir_info, 'f_cc') && max(abs(info.f_cc(:) - D.ir_info.f_cc(:)) ./ D.ir_info.f_cc(:)) > 1e-8
            warning('add_sc_displacement:Mismatch', '%s: CC frequencies differ from the run, skipped.', files(k).name);
            continue
        end
        du = sc_displacement(Pc, rom.n_bnd, contact.N, info.R_res, D.contact_force, D.t);
        dy = extract_contact_response(Struct, contact.Interfaces, labels, du);

        y_contact_no_sc = D.y_contact;
        y_contact = D.y_contact;
        worst = 0;
        for i = 1:numel(labels)
            lbl = labels{i};
            for c = intersect(fieldnames(dy.(lbl))', {'X', 'Y', 'Z', 'U', 'normal'})
                y_contact.(lbl).(c{1}) = y_contact.(lbl).(c{1}) + dy.(lbl).(c{1});
            end
            act = y_contact.(lbl).force > 0;
            g = contact.Interfaces.(lbl).gap_nodes(:);
            p = y_contact.(lbl).normal - g;
            if any(act(:)), worst = max(worst, max(abs(p(act) - y_contact.(lbl).pen(act)))); end
        end
        ir_info = D.ir_info; ir_info.sc_displacement = true;
        save(fname, 'y_contact', 'y_contact_no_sc', 'ir_info', '-append');
        fprintf('  %-46s updated | max |(normal-gap) - pen| on active = %.2e m\n', files(k).name, worst);
    end
end
