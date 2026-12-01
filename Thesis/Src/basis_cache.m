function cache = basis_cache(Struct, contact, n_modes, cache_file)
%BASIS_CACHE Normal modes and Rubin attachment modes, computed once and reused.
%
%   cache = BASIS_CACHE(Struct, contact, n_modes, cache_file)
%
% Loads cache_file if it exists and belongs to this model and interface,
% computes what is missing and saves it, then attaches the result to the
% structure (Struct.basis_cache). From then on:
%
%   Struct.compute_eigenmodes  takes frequencies and shapes from the cache
%   RomMC (MT, MC)             takes the modes from the cache
%   RomRubin                   takes the modes and reads Psi_a from the file
%
% WHAT IS STORED (cache_file, -v7.3, uncompressed)
%   Phi     [n x n_modes] modes of the constrained model, sorted and mass
%           normalised exactly as RomRubin and RomMC do it
%   omega2  [n_modes x 1] squared circular frequencies
%   Psi_a   [n x n_bnd]   Kc \ F_int, the attachment modes of the interface.
%           It depends on the model and the interface only, not on phi
%   key     fingerprint of model and interface; a file whose key does not
%           match is refused rather than silently reused
%
% COST. On the fine mesh (118347 DOFs, n_bnd = 11240) Psi_a is ~10.6 GB and
% takes ~12 min to compute (Kc \ F_int); eigs for 500 modes ~4 min, and it was
% called three times per run (structure, MT, Rubin). Loading the file takes a
% fraction of that. In memory the cache keeps the modes only; Psi_a is read by
% RomRubin when it builds the basis and released afterwards.
%
% REPRODUCIBILITY. The modes are computed by the same eigs call as RomRubin
% with n_modes modes, so a run with phi = n_modes is bit-identical to one
% without the cache. A smaller phi takes the first columns of that solution,
% which differs from eigs called with fewer modes at rounding level.
% A cache with fewer modes than asked is extended (eigs again, Psi_a kept).
%
% See also ROMRUBIN, ROMMC, FESTRUCTURE.

    Kc = Struct.AssemblyObj.constrain_matrix(Struct.K);
    Mc = Struct.AssemblyObj.constrain_matrix(Struct.M);
    n  = size(Kc, 1);
    dofs = contact.dofs(:);
    key  = make_key(Struct, Kc, Mc, dofs);

    have_file = isfile(cache_file);
    cache = struct('Phi', [], 'omega2', [], 'contact_dofs', dofs, 'file', cache_file);
    has_psi = false;

    if have_file
        fprintf('Basis cache: %s\n', cache_file);
        info = whos('-file', cache_file);
        S = load(cache_file, 'key');
        if ~same_key(S.key, key)
            error('basis_cache:Mismatch', ...
                ['%s was built for a different model or interface (%s). Delete ' ...
                 'it or give this run another cache file.'], cache_file, ...
                 describe_mismatch(S.key, key));
        end
        S = load(cache_file, 'Phi', 'omega2');
        cache.Phi = S.Phi;  cache.omega2 = S.omega2;
        has_psi = any(strcmp({info.name}, 'Psi_a'));
        fprintf('  %d modes cached, Psi_a %s\n', size(cache.Phi, 2), ...
            ternary(has_psi, 'cached', 'missing'));
    end

    if size(cache.Phi, 2) < n_modes
        fprintf('Basis cache: computing %d modes...\n', n_modes);  t0 = tic;
        % Same call, sort and normalisation as RomRubin.build and RomMC.build,
        % so that a run with phi = n_modes is bit-identical.
        [Phi, D] = eigs(Kc, Mc, n_modes, 'smallestabs');
        [~, sort_idx] = sort(diag(D));
        Phi = Phi(:, sort_idx);
        D = D(sort_idx, sort_idx);
        omega2 = diag(D);
        for i = 1:size(Phi, 2)
            Phi(:, i) = Phi(:, i) / sqrt(Phi(:, i)' * Mc * Phi(:, i));
        end
        cache.Phi = Phi;  cache.omega2 = omega2;
        fprintf('  done in %.0f s\n', toc(t0));
        save_part(cache_file, struct('key', key, 'Phi', Phi, 'omega2', omega2, ...
            'contact_dofs', dofs), have_file);
        have_file = true;
    end

    if ~has_psi
        fprintf('Basis cache: computing Psi_a (%d interface DOFs)...\n', numel(dofs));  t0 = tic;
        F_int = sparse(dofs, 1:numel(dofs), 1, n, numel(dofs));
        Psi_a = full(Kc \ F_int);         % same solve as RomRubin, stored dense
        fprintf('  done in %.0f s, saving %.1f GB...\n', toc(t0), 8*numel(Psi_a)/1e9);  t0 = tic;
        save_part(cache_file, struct('Psi_a', Psi_a), have_file);
        clear Psi_a
        fprintf('  saved in %.0f s\n', toc(t0));
    end

    Struct.basis_cache = cache;
end

% =====================================================================
function save_part(file, s, append)
% -v7.3 because Psi_a is above the 2 GB limit of the older format;
% uncompressed because compressing 10 GB of doubles takes far longer than
% it saves on disk.
    if append
        save(file, '-struct', 's', '-append');
    else
        save(file, '-struct', 's', '-v7.3', '-nocompression');
    end
end

function key = make_key(Struct, Kc, Mc, dofs)
% Enough to tell two models or two interfaces apart: sizes, the contact DOFs
% and the global sums of K and M (which move with mesh, material, boundary
% conditions and local frames).
    key = struct('mesh_file', Struct.mesh_file, 'n_dofs', size(Kc, 1), ...
        'nnz_K', nnz(Kc), 'sum_K', full(sum(abs(Kc), 'all')), ...
        'sum_M', full(sum(abs(Mc), 'all')), 'contact_dofs', dofs, ...
        'frames', isprop(Struct, 'Trot') && ~isempty(Struct.Trot));
end

function ok = same_key(a, b)
% Exact on the integers, relative 1e-12 on the sums: the same model assembled
% on another machine may differ in the last bits.
    ok = strcmp(a.mesh_file, b.mesh_file) && a.n_dofs == b.n_dofs && ...
         a.nnz_K == b.nnz_K && isequal(a.contact_dofs, b.contact_dofs) && ...
         a.frames == b.frames && ...
         abs(a.sum_K - b.sum_K) <= 1e-12 * abs(b.sum_K) && ...
         abs(a.sum_M - b.sum_M) <= 1e-12 * abs(b.sum_M);
end

function s = describe_mismatch(a, b)
    f = {};
    if ~strcmp(a.mesh_file, b.mesh_file), f{end+1} = 'mesh file'; end
    if a.n_dofs ~= b.n_dofs || a.nnz_K ~= b.nnz_K, f{end+1} = 'model size'; end
    if ~isequal(a.contact_dofs, b.contact_dofs), f{end+1} = 'contact DOFs'; end
    if a.frames ~= b.frames, f{end+1} = 'local frames'; end
    if abs(a.sum_K - b.sum_K) > 1e-12 * abs(b.sum_K), f{end+1} = 'stiffness'; end
    if abs(a.sum_M - b.sum_M) > 1e-12 * abs(b.sum_M), f{end+1} = 'mass'; end
    s = strjoin(f, ', ');
end

function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end
