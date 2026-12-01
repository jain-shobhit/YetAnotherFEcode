%% TEST_05_SPECTRALANALYSIS  Spectrograms and modal responses of the transients
% =====================================================================
%  WHICH FREQUENCIES, WHICH MODES - no reference model needed
%
%  Two views of the same runs, answering two different questions.
%
%  1. SPECTROGRAMS: which frequencies are excited, and when. A short-time FFT
%     of the response of one node per bumpstop. Every impact shows up as a
%     broadband burst followed by the ring-down of what it excited, so a ROM
%     that cannot represent a band leaves that band empty where the FOM does
%     not. Needs only t and y_contact, which every result file holds.
%
%  2. MODAL RESPONSES: which modes of the FOM take the energy. The response
%     is projected on the mass-normalised eigenmodes of the constrained FOM,
%
%         eta_k(t) = phi_k' * M * u(t),   U_k = 1/2 w_k^2 eta_k^2
%
%     and the strain energy per mode says how many modes the transient really
%     needs. Strain rather than total energy because it is EXACT at every
%     output instant: the kinetic part would need the velocity, i.e. a finite
%     difference on the output grid, and on this model the modes pass the
%     Nyquist frequency of a 10 ns grid (50 MHz) around mode 200. The kinetic
%     energy is used only in the energy balance, on both sides alike.
%     The contact couples the modes, so eta_k are not independent coordinates;
%     the projection is only a change of basis and stays valid as a diagnostic.
%     Needs the whole displacement field: u_full, written by the FOM when
%     cfg.save_full_field is set and by the ROMs when cfg.save_rom_full_field
%     is set. Files without it are skipped here and still get a spectrogram.
%
%  The eigenmodes are computed once and cached in the results folder
%  (modal_basis_<N>.mat), together with the constrained M and K, so later runs
%  of this script do not rebuild the model.
%
%  Set pp_results_dir / pp_select_files before calling to skip the dialogs,
%  as in test_05_plotTransients.
% =====================================================================
if exist('pp_results_dir', 'var') && ~isempty(pp_results_dir)
    pp_dir = pp_results_dir;
else
    pp_dir = '';
end
if exist('pp_select_files', 'var') && ~isempty(pp_select_files)
    pp_sel = pp_select_files;
else
    pp_sel = [];
end
clearvars -except pp_dir pp_sel; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
% The modal part rebuilds the FE model when the cache is missing, and that
% needs the YaFEc classes, which only startup.m puts on the path.
if ~exist('KirchoffMaterial', 'class')
    run(fullfile(test_root, '..', '..', 'startup.m'));
end

%% --- Options ----------------------------------------------------------

% Empty -> a dialog lists the files. Otherwise a cell of names or a pattern.
select_files = '';
if ~isempty(pp_sel), select_files = pp_sel; end

% Time window [us] for the plots and for the time averages. Empty -> whole run.
t_window = [];

% --- Spectrograms ---
% Displacement is dominated by the lowest frequencies and flattens the rest of
% the picture; velocity and acceleration weigh the high bands up by w and w^2.
spec_signal    = 'velocity';   % 'displacement' | 'velocity' | 'acceleration'
% 'deepest' follows the node that penetrates most (the one the contact force
% acts through, as in test_05_plotTransients); 'mean' averages the face, which
% suppresses the local modes of the tab and keeps the global ones.
spec_node      = 'deepest';    % 'deepest' | 'mean'
% 'contact' -> only the faces that were hit in at least one file.
spec_faces     = 'contact';    % 'contact' | 'all' | {'stop_A_bot', ...}
% Window length sets the trade-off: delta_f = 1/window. At 0.5 us that is
% 2 MHz, which separates the contact bursts in time but not the modes below a
% few MHz. The lowest modes (7 kHz, period 140 us) are invisible in any case on
% a 10-100 us run: a spectrogram here speaks about the MHz band only.
spec_window_us = 0.5;
spec_overlap   = 0.9;          % fraction of the window
spec_fmax_MHz  = [];           % empty -> Nyquist of the output grid
spec_dyn_dB    = 60;           % colour range below the peak, shared per face

% --- Modal responses ---
do_modal        = true;
% On the 3D accelerometer: mode 100 is at 23 MHz, 200 at 46, 500 at 103 MHz.
% eigs takes ~15 s for 300 modes and ~80 s for 1000, once, then the cache.
modal_n         = 500;         % eigenmodes of the constrained FOM
modal_top       = 6;           % modal coordinates drawn one by one
modal_fractions = [0.9 0.99 0.999];

%% --- 1. Results folder ------------------------------------------------
if isempty(pp_dir)
    results_dir = uigetdir(fullfile(test_root, 'results'), 'Select the results folder');
    if isequal(results_dir, 0), error('SA:NoFolder', 'No folder selected.'); end
else
    results_dir = pp_dir;
    if ~isfolder(results_dir)
        error('SA:NoFolder', 'pp_results_dir does not exist: %s', results_dir);
    end
end
fprintf('Folder: %s\n', results_dir);

cfg_file = fullfile(results_dir, 'run_config.mat');
if ~isfile(cfg_file)
    error('SA:NoConfig', 'run_config.mat is missing from %s.', results_dir);
end
R = load(cfg_file);
[faces, face_gap] = interface_table(R, false);
n_faces = numel(faces);

%% --- 2. Which files ---------------------------------------------------
listing = [dir(fullfile(results_dir, 'FOM*.mat')); ...
           dir(fullfile(results_dir, 'ROM_*.mat'))];
if isempty(listing)
    error('SA:NoResults', 'No FOM*.mat or ROM_*.mat in %s.', results_dir);
end
names = {listing.name};

if isempty(select_files)
    [pick, ok] = listdlg('ListString', names, 'SelectionMode', 'multiple', ...
        'Name', 'Spectral analysis', 'PromptString', 'Files to analyse:', ...
        'ListSize', [420 320], 'InitialValue', 1:min(3, numel(names)));
    if ~ok, fprintf('Nothing selected.\n'); return; end
    sel = names(pick);
elseif ischar(select_files) || isstring(select_files)
    hit = dir(fullfile(results_dir, char(select_files)));
    sel = {hit.name};
    if isempty(sel), error('SA:NoMatch', 'Nothing matches %s.', char(select_files)); end
else
    sel = select_files;
end

%% --- 3. Load the contact response -------------------------------------
D = struct('name', {}, 'label', {}, 't', {}, 'y', {}, 'has_u', {});
for i = 1:numel(sel)
    fpath = fullfile(results_dir, sel{i});
    w     = whos('-file', fpath);
    vars  = {w.name};
    if ~ismember('y_contact', vars)
        warning('SA:NoResponse', '%s holds no y_contact, skipped.', sel{i});
        continue
    end
    S = load(fpath, 't', 'y_contact');
    % Only the named labels: a bare load(fpath) would also pull in u_full.
    lab_vars = intersect(vars, {'model_tag', 'model', 'n_modes', 'n_cc'});
    M = struct();
    if ~isempty(lab_vars), M = load(fpath, lab_vars{:}); end
    if isfield(M, 'model_tag'),  lbl = M.model_tag;
    elseif isfield(M, 'model'),  lbl = M.model;
    else,                        lbl = strrep(sel{i}, '.mat', '');
    end
    if isfield(M, 'n_modes') && ~isempty(M.n_modes) && ~startsWith(lbl, 'FOM')
        lbl = sprintf('%s phi=%d', lbl, M.n_modes);
    end
    if isfield(M, 'n_cc') && ~isempty(M.n_cc) && M.n_cc > 0
        lbl = sprintf('%s, n_cc=%d', lbl, M.n_cc);
    end
    D(end+1) = struct('name', sel{i}, 'label', lbl, 't', S.t(:)', ...
        'y', S.y_contact, 'has_u', ismember('u_full', vars)); %#ok<SAGROW>
end
if isempty(D), error('SA:Empty', 'None of the selected files holds a response.'); end
n_mod = numel(D);
fprintf('%d file(s):\n', n_mod);
for i = 1:n_mod
    fprintf('  %-45s u_full: %s\n', D(i).label, string(D(i).has_u));
end

% One output grid for everything below. Runs of different length are cut to
% the shortest, since a spectrogram or a modal error needs common instants.
dt = D(1).t(2) - D(1).t(1);
nt = min(arrayfun(@(d) numel(d.t), D));
for i = 1:n_mod
    if abs((D(i).t(2) - D(i).t(1)) - dt) > 1e-6*dt
        error('SA:Grid', '%s is on a different output grid.', D(i).name);
    end
end
t    = D(1).t(1:nt);
t_us = 1e6 * t;
if isempty(t_window), in_win = true(1, nt);
else,                 in_win = t_us >= t_window(1) & t_us <= t_window(2);
end

% Contact state per face and model, on the common grid.
active = false(n_faces, nt, n_mod);
for i = 1:n_mod
    for f = 1:n_faces
        active(f, :, i) = any(D(i).y.(faces{f}).normal(:, 1:nt) > face_gap(f), 1);
    end
end

%% --- 4. Spectrograms --------------------------------------------------
if ischar(spec_faces) || isstring(spec_faces)
    switch lower(char(spec_faces))
        case 'all',     f_show = 1:n_faces;
        case 'contact', f_show = find(any(any(active, 2), 3))';
        otherwise, error('SA:Faces', 'spec_faces must be ''all'', ''contact'' or a cell.');
    end
    if isempty(f_show)
        fprintf('No face was hit: spectrograms of every face instead.\n');
        f_show = 1:n_faces;
    end
else
    f_show = find(ismember(faces, spec_faces));
end

% Reference node per face, from the first file, as in test_05_plotTransients.
ref_node = ones(1, n_faces);
for f = 1:n_faces
    un  = D(1).y.(faces{f}).normal;
    pen = max(un - face_gap(f), [], 2);
    if any(pen > 0), [~, ref_node(f)] = max(pen);
    else,            [~, ref_node(f)] = max(max(abs(un), [], 2));
    end
end

Fs  = 1/dt;
nw  = max(8, round(spec_window_us*1e-6 / dt));
nov = min(nw - 1, round(spec_overlap * nw));
nfft = max(256, 2^nextpow2(4*nw));
if isempty(spec_fmax_MHz), f_top = Fs/2/1e6; else, f_top = spec_fmax_MHz; end
fprintf('\nSpectrogram: %s of the %s node, window %.2f us (%d samples), delta_f %.2f MHz, Nyquist %.1f MHz\n', ...
    spec_signal, spec_node, nw*dt*1e6, nw, Fs/nw/1e6, Fs/2/1e6);

figS = figure('Name', 'Spectrograms', 'NumberTitle', 'off', 'Color', 'w', ...
              'Position', [40 40 min(1700, 380*n_mod + 120), min(1000, 210*numel(f_show) + 80)]);
tlS  = tiledlayout(figS, numel(f_show), n_mod, 'TileSpacing', 'compact', 'Padding', 'compact');
axS  = gobjects(numel(f_show), n_mod);

for r = 1:numel(f_show)
    f = f_show(r);
    P = cell(1, n_mod);
    for i = 1:n_mod
        un = D(i).y.(faces{f}).normal(:, 1:nt);
        if strcmpi(spec_node, 'mean'), x = mean(un, 1); else, x = un(ref_node(f), :); end
        switch lower(spec_signal)
            case 'displacement'
            case 'velocity',     x = gradient(x, dt);
            case 'acceleration', x = gradient(gradient(x, dt), dt);
            otherwise, error('SA:Signal', 'Unknown spec_signal ''%s''.', spec_signal);
        end
        [s, fr, ts] = spectrogram(x - mean(x), hann(nw, 'periodic'), nov, nfft, Fs);
        P{i} = 10*log10(abs(s).^2 + realmin);
    end
    % Shared colour scale along the row, so the same colour is the same level
    % in the FOM and in every ROM: that is what makes an empty band visible.
    p_max = max(cellfun(@(p) max(p(:)), P));
    for i = 1:n_mod
        ax = nexttile(tlS);  axS(r, i) = ax;
        imagesc(ax, 1e6*(ts + t(1)), fr/1e6, P{i});
        axis(ax, 'xy');  hold(ax, 'on');
        clim(ax, [p_max - spec_dyn_dB, p_max]);
        ylim(ax, [0 f_top]);
        % Contact intervals of this face, as a strip along the top edge.
        act = active(f, :, i);
        plot(ax, t_us(act), 0.97*f_top*ones(1, nnz(act)), 'w.', 'MarkerSize', 5);
        if r == 1, title(ax, D(i).label, 'Interpreter', 'none'); end
        if i == 1, ylabel(ax, {faces{f}, 'f [MHz]'}, 'Interpreter', 'none'); end
        if r == numel(f_show), xlabel(ax, 't [\mus]'); end
        if i == n_mod, cb = colorbar(ax); cb.Label.String = 'dB'; end
    end
end
linkaxes(axS(:), 'xy');
if ~isempty(t_window), xlim(axS(1), t_window); end
title(tlS, sprintf(['Spectrograms of the %s (%s node) - window %.2f us, ' ...
    '\\Deltaf = %.2f MHz, white dots = contact'], spec_signal, spec_node, ...
    nw*dt*1e6, Fs/nw/1e6));

%% --- 5. Modal responses -----------------------------------------------
if ~do_modal
    return
end
with_u = find([D.has_u]);
if isempty(with_u)
    fprintf(['\nModal analysis skipped: none of the selected files holds ' ...
        'u_full.\nSet cfg.save_full_field (FOM) or cfg.save_rom_full_field ' ...
        '(ROM) in test_05_main and rerun.\n']);
    return
end

% --- Eigenbasis: from the cache when possible ---
% Any cached basis with at least modal_n modes of the same mesh will do; the
% first modal_n columns of a larger one are the same modes.
cache = '';
cands = dir(fullfile(results_dir, 'modal_basis_*.mat'));
best  = inf;
for c = 1:numel(cands)
    tok = regexp(cands(c).name, 'modal_basis_(\d+)\.mat', 'tokens', 'once');
    if isempty(tok), continue; end
    nc = str2double(tok{1});
    if nc >= modal_n && nc < best, best = nc; cache = fullfile(results_dir, cands(c).name); end
end
if ~isempty(cache)
    B = load(cache);
    if ~strcmp(B.mesh_file, R.cfg.mesh_file)
        warning('SA:CacheMesh', 'Cache %s is for mesh %s, rebuilding.', cache, B.mesh_file);
        cache = '';
    end
end
if isempty(cache)
    fprintf('\nBuilding the FE model for the modal basis...\n');
    St = FeStructure();
    St.mesh_file = R.cfg.mesh_file;  St.element_type = R.cfg.element_type;
    St.E = R.cfg.E;  St.nu = R.cfg.nu;  St.rho = R.cfg.rho;
    St.set_specs = R.cfg.node_sets;  St.bc_sets = R.cfg.bc_sets;
    evalc('St.build()');
    Kc = St.AssemblyObj.constrain_matrix(St.K);
    Mc = St.AssemblyObj.constrain_matrix(St.M);
    fprintf('Computing %d eigenmodes of the constrained FOM (%d DOFs)...\n', modal_n, size(Kc, 1));
    t_eig = tic;
    [V, L] = eigs(Kc, Mc, modal_n, 'smallestabs');
    [w2, ord] = sort(real(diag(L)));
    V = V(:, ord);
    % Mass normalisation, so eta_k = phi_k'*M*u is the modal coordinate and
    % the modal energies add up to the physical ones.
    V = V ./ sqrt(sum(V .* (Mc*V), 1));
    fprintf('  done in %.0f s\n', toc(t_eig));
    mesh_file = R.cfg.mesh_file; %#ok<NASGU>
    cache = fullfile(results_dir, sprintf('modal_basis_%d.mat', modal_n));
    save(cache, 'V', 'w2', 'Kc', 'Mc', 'mesh_file', '-v7.3');
    fprintf('  cached in %s\n', cache);
    B = struct('V', V, 'w2', w2, 'Kc', Kc, 'Mc', Mc);
    clear St V L
end
V  = B.V(:, 1:modal_n);
w  = sqrt(max(B.w2(1:modal_n), 0));  w = w(:);
fk = w / (2*pi);
Kc = B.Kc;  Mc = B.Mc;
clear B
fprintf('Modal basis: %d modes, %.4g Hz ... %.4g MHz\n', modal_n, fk(1), fk(end)/1e6);
% The kinetic part of the energy balance uses a central difference on the
% output grid, which underestimates the velocity by sin(w dt)/(w dt): 1.6% at
% f = Fs/20, 10% at f = Fs/8. It enters the balance only, on both sides.
f_fd = Fs/8;
if fk(end) > f_fd
    fprintf(['  note: %d of the %d modes lie above Fs/8 = %.1f MHz: their kinetic ' ...
        'energy (balance only) is biased low by more than 10%%.\n'], ...
        nnz(fk > f_fd), modal_n, f_fd/1e6);
end

% --- Projection ---
A = struct('i', {}, 'label', {}, 'eta', {}, 'E', {}, 'miss_pot', {}, ...
           'miss_kin', {}, 'E_tot', {}, 'U_str', {}, 't_first', {});
for i = with_u
    U = load(fullfile(results_dir, D(i).name), 'u_full');
    U = U.u_full(:, 1:nt);
    if size(U, 1) ~= size(Mc, 1)
        warning('SA:Size', '%s: u_full has %d rows, the model %d. Skipped.', ...
            D(i).name, size(U, 1), size(Mc, 1));
        continue
    end
    eta  = V' * (Mc * U);                  % modal coordinates, modal_n x nt
    etad = gradient(eta, dt);
    Epot = 0.5 * (w.^2) .* eta.^2;
    Ekin = 0.5 * etad.^2;

    % Energy balance against the physical field. The potential part is exact:
    % K-orthogonality makes 1/2 u'Ku the sum of 1/2 w_k^2 eta_k^2 over ALL the
    % modes, so the difference is the strain energy in the modes not computed.
    % The kinetic part uses the same finite difference on both sides.
    Ud    = gradient(U, dt);
    U_str = 0.5 * sum(U  .* (Kc * U),  1);
    T_kin = 0.5 * sum(Ud .* (Mc * Ud), 1);
    clear U Ud
    % Undefined while the structure is still at rest (t = 0, before the pulse
    % builds up): NaN there instead of a meaningless 1, so neither the plot nor
    % the printed maximum is dominated by the first samples.
    miss_pot = 1 - sum(Epot, 1) ./ U_str;
    miss_kin = 1 - sum(Ekin, 1) ./ T_kin;
    miss_pot(U_str <= 1e-9 * max(U_str)) = NaN;
    miss_kin(T_kin <= 1e-9 * max(T_kin)) = NaN;

    t_first = t_us(find(any(active(:, :, i), 1), 1));
    if isempty(t_first), t_first = NaN; end
    A(end+1) = struct('i', i, 'label', D(i).label, 'eta', eta, ...
        'E', Epot, 'miss_pot', miss_pot, 'miss_kin', miss_kin, ...
        'E_tot', U_str + T_kin, 'U_str', U_str, 't_first', t_first); %#ok<SAGROW>
end
n_a = numel(A);
if n_a == 0, return; end

% Reference for the mode ranking and for the per-mode error: the first FOM with
% a full field, otherwise simply the first file with one.
i_ref = find(startsWith({A.label}, 'FOM'), 1);
if isempty(i_ref), i_ref = 1; end
Ebar = cell2mat(arrayfun(@(a) mean(a.E(:, in_win), 2), A, 'UniformOutput', false));

% --- Console summary ---
fprintf('\nModes needed to carry a fraction of the time-averaged strain energy (window %s):\n', ...
    ternary(isempty(t_window), 'whole run', sprintf('%g-%g us', t_window)));
fprintf('  %-40s', 'model');
fprintf('   %6.2f%% (n, f)      ', 100*modal_fractions);
fprintf('  strain outside basis (time-avg, max) | kinetic (max)\n');
for a = 1:n_a
    c = cumsum(Ebar(:, a)) / sum(Ebar(:, a));
    fprintf('  %-40s', A(a).label);
    for q = modal_fractions
        k = find(c >= q, 1);
        if isempty(k), fprintf('   > %4d (> %6.2f MHz)', modal_n, fk(end)/1e6);
        else,          fprintf('   %4d (%7.3f MHz)  ', k, fk(k)/1e6);
        end
    end
    % Time-averaged share of the strain energy beyond the computed modes: the
    % cumulative fractions above are relative to the computed modes only, so
    % this says how much they leave out.
    avg_out = 1 - sum(Ebar(:, a)) / mean(A(a).U_str(in_win));
    fprintf('  %.2e, %.2e | %.2e\n', avg_out, ...
        max(A(a).miss_pot(in_win), [], 'omitnan'), max(A(a).miss_kin(in_win), [], 'omitnan'));
end

colors = lines(n_a);

% --- M1: modal energy maps ---
figM1 = figure('Name', 'Modal energy maps', 'NumberTitle', 'off', 'Color', 'w', ...
               'Position', [60 60 min(1700, 420*n_a + 100), 480]);
tl1 = tiledlayout(figM1, 1, n_a, 'TileSpacing', 'compact', 'Padding', 'compact');
lE  = cellfun(@(e) log10(e + realmin), {A.E}, 'UniformOutput', false);
e_max = max(cellfun(@(x) max(x(:)), lE));
ax1 = gobjects(1, n_a);
for a = 1:n_a
    ax1(a) = nexttile(tl1);
    surface(ax1(a), t_us, fk/1e6, lE{a}, 'EdgeColor', 'none');
    view(ax1(a), 2);  set(ax1(a), 'YScale', 'log', 'Layer', 'top');  box(ax1(a), 'on');
    axis(ax1(a), 'tight');  clim(ax1(a), [e_max - 8, e_max]);  hold(ax1(a), 'on');
    if ~isnan(A(a).t_first)
        xline(ax1(a), A(a).t_first, 'w--', 'first contact', 'LabelColor', 'w');
    end
    title(ax1(a), A(a).label, 'Interpreter', 'none');
    xlabel(ax1(a), 't [\mus]');
    if a == 1, ylabel(ax1(a), 'mode frequency [MHz]'); end
end
cb = colorbar(ax1(end));  cb.Label.String = 'log_{10} U_k';
linkaxes(ax1, 'xy');
if ~isempty(t_window), xlim(ax1(1), t_window); end
title(tl1, 'Strain energy per FOM mode, U_k = \omega_k^2\eta_k^2/2 - 8 decades shown');

% --- M2: distribution over the modes ---
has_err = n_a > 1;
figM2 = figure('Name', 'Modal energy distribution', 'NumberTitle', 'off', 'Color', 'w', ...
               'Position', [80 80 1300, 430]);
tl2 = tiledlayout(figM2, 1, 2 + has_err, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(tl2);  hold(ax, 'on');  grid(ax, 'on');  box(ax, 'on');
for a = 1:n_a
    plot(ax, fk/1e6, Ebar(:, a), '.', 'Color', colors(a, :), 'MarkerSize', 9, ...
        'DisplayName', A(a).label);
end
set(ax, 'XScale', 'log', 'YScale', 'log');
xlabel(ax, 'mode frequency [MHz]');  ylabel(ax, 'time-averaged U_k');
title(ax, 'Strain energy per mode');
legend(ax, 'Location', 'southwest', 'Interpreter', 'none');

ax = nexttile(tl2);  hold(ax, 'on');  grid(ax, 'on');  box(ax, 'on');
for a = 1:n_a
    stairs(ax, fk/1e6, cumsum(Ebar(:, a)) / sum(Ebar(:, a)), 'Color', colors(a, :), ...
        'LineWidth', 1.4, 'DisplayName', A(a).label);
end
yline(ax, modal_fractions, ':', compose('%g %%', 100*modal_fractions), ...
    'LabelHorizontalAlignment', 'left', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
set(ax, 'XScale', 'log');  ylim(ax, [0 1.02]);
xlabel(ax, 'mode frequency [MHz]');  ylabel(ax, 'cumulative fraction');
title(ax, 'Cumulative strain energy (of the computed modes)');

if has_err
    % Per-mode trajectory error, only on the modes that matter in the
    % reference: a relative error on a mode that carries 1e-12 of the energy
    % is noise over noise.
    ax = nexttile(tl2);  hold(ax, 'on');  grid(ax, 'on');  box(ax, 'on');
    keep = Ebar(:, i_ref) > 1e-6 * max(Ebar(:, i_ref));
    er = A(i_ref).eta(:, in_win);
    for a = setdiff(1:n_a, i_ref)
        ea  = A(a).eta(:, in_win);
        err = 100 * vecnorm(ea - er, 2, 2) ./ max(vecnorm(er, 2, 2), realmin);
        plot(ax, fk(keep)/1e6, err(keep), '.', 'Color', colors(a, :), 'MarkerSize', 9, ...
            'DisplayName', A(a).label);
    end
    set(ax, 'XScale', 'log', 'YScale', 'log');
    yline(ax, [1 10 100], ':', {'1 %', '10 %', '100 %'}, 'LabelHorizontalAlignment', 'left', 'Color', [0.4 0.4 0.4], ...
        'HandleVisibility', 'off');
    xlabel(ax, 'mode frequency [MHz]');  ylabel(ax, '||\eta_k - \eta_k^{ref}|| / ||\eta_k^{ref}|| [%]');
    title(ax, sprintf('Error per mode vs %s', A(i_ref).label), 'Interpreter', 'none');
    legend(ax, 'Location', 'northwest', 'Interpreter', 'none');
end

% --- M3: energy balance ---
figM3 = figure('Name', 'Modal energy balance', 'NumberTitle', 'off', 'Color', 'w', ...
               'Position', [100 100 1100, 560]);
tl3 = tiledlayout(figM3, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax3 = [nexttile(tl3), nexttile(tl3)];
for k = 1:2, hold(ax3(k), 'on'); grid(ax3(k), 'on'); box(ax3(k), 'on'); end
for a = 1:n_a
    plot(ax3(1), t_us, A(a).E_tot, 'Color', colors(a, :), 'LineWidth', 1.2, ...
        'DisplayName', A(a).label);
    semilogy(ax3(2), t_us, max(A(a).miss_pot, 1e-12), '-', 'Color', colors(a, :), ...
        'LineWidth', 1.2, 'DisplayName', [A(a).label ' - strain']);
    semilogy(ax3(2), t_us, max(A(a).miss_kin, 1e-12), ':', 'Color', colors(a, :), ...
        'LineWidth', 1.2, 'DisplayName', [A(a).label ' - kinetic']);
end
set(ax3(2), 'YScale', 'log');  ylim(ax3(2), [1e-12 1]);
ylabel(ax3(1), 'E = u^TKu/2 + v^TMv/2');
ylabel(ax3(2), 'fraction outside the basis');  xlabel(ax3(2), 't [\mus]');
title(ax3(1), 'Total energy');
title(ax3(2), sprintf('Energy not carried by the first %d modes (strain: exact; kinetic: finite difference)', modal_n));
legend(ax3(1), 'Location', 'best', 'Interpreter', 'none');
legend(ax3(2), 'Location', 'best', 'Interpreter', 'none');
linkaxes(ax3, 'x');
if ~isempty(t_window), xlim(ax3(1), t_window); end

% --- M4: the dominant modal coordinates ---
[~, top] = sort(Ebar(:, i_ref), 'descend');
top = sort(top(1:min(modal_top, modal_n)));
n_rows = ceil(numel(top) / 2);
figM4 = figure('Name', 'Modal coordinates', 'NumberTitle', 'off', 'Color', 'w', ...
               'Position', [120 40 1200, 220*n_rows]);
tl4 = tiledlayout(figM4, n_rows, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax4 = gobjects(numel(top), 1);
for j = 1:numel(top)
    ax4(j) = nexttile(tl4);  hold(ax4(j), 'on');  grid(ax4(j), 'on');  box(ax4(j), 'on');
    title(ax4(j), sprintf('mode %d - %.4g kHz - %.1f %% of the strain energy of %s', top(j), ...
        fk(top(j))/1e3, 100*Ebar(top(j), i_ref)/sum(Ebar(:, i_ref)), A(i_ref).label), ...
        'Interpreter', 'none');
    ylabel(ax4(j), '\eta_k');
    if j > numel(top) - 2, xlabel(ax4(j), 't [\mus]'); end
end
vis_links = {};
for a = 1:n_a
    h = gobjects(numel(top), 1);
    for j = 1:numel(top)
        if a == 1, sty = '-'; lw = 1.8; else, sty = '--'; lw = 1.3; end
        h(j) = plot(ax4(j), t_us, A(a).eta(top(j), :), sty, 'Color', colors(a, :), ...
            'LineWidth', lw);
        if j == 1, h(j).DisplayName = A(a).label; else, h(j).HandleVisibility = 'off'; end
    end
    % One legend entry switches the model in every tile.
    vis_links{end+1} = linkprop(h, 'Visible'); %#ok<SAGROW>
end
setappdata(figM4, 'VisibilityLinks', vis_links);
linkaxes(ax4, 'x');
if ~isempty(t_window), xlim(ax4(1), t_window); end
legend(ax4(1), 'Location', 'best', 'Interpreter', 'none');
title(tl4, sprintf('The %d modes with the most strain energy in %s', numel(top), A(i_ref).label), ...
    'Interpreter', 'none');

fprintf('\nDone: spectrograms of %d face(s), modal analysis of %d file(s).\n', ...
    numel(f_show), n_a);

% =====================================================================
function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end
