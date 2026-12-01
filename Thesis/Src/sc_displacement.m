function du = sc_displacement(Pc, n_bnd, N, R_res, cf, t)
%SC_DISPLACEMENT Displacement of the truncated CC modes under the contact force.
%
%   du = SC_DISPLACEMENT(Pc, n_bnd, N, R_res, cf, t)
%
% With the static correction the reduced coordinates carry only the retained
% CC modes; the truncated ones respond quasi-statically to the contact force
% and their deflection enters the contact law, not the state. Leaving it out
% of the saved displacements makes the contact nodes look as if they had
% sunk into the wall: the penetration read from them is p_ROM, while the
% springs saw p_ROM - S f = f/k. This puts it back.
%
% In the ROM's interface coordinates the deflection is
%
%       dq_b = R_res * (-N_b' f),     N_b = N * Pc(:, 1:n_bnd)
%
% (the contact force pushes the node away from the wall, hence the sign), so
% that N_b * dq_b = -S f with S = N_b R_res N_b', exactly the term of the
% contact law. Mapped to the physical DOFs through the interface columns of Pc.
%
% INPUT
%   Pc     [n_free x r]  reduced -> physical (free DOFs), BEFORE the CC reduction
%   n_bnd  number of ROM interface coordinates (the head of the reduced vector)
%   N      [n_c x n_free] contact operator
%   R_res  [n_bnd x n_bnd] residual flexibility of the truncated CC modes, in
%          the ROM's interface coordinates (interface_reduction, info.R_res)
%   cf     contact force from the solver: .t [1 x n_f], .F [n_c x n_f]
%   t      output grid of the displacement history
%
% OUTPUT
%   du     [n_free x numel(t)] correction to ADD to Pc*q_full. Zero wherever
%          no constraint is active: the term exists only during an impact.
%
% The force must be sampled at the output instants themselves (which is what
% attach_contact_force also requires), so the correction is exact there.
%
% See also INTERFACE_REDUCTION, ATTACH_CONTACT_FORCE, CONTACT_SOLVE.

    [ok, idx] = ismembertol(t, cf.t, 1e-6, 'DataScale', max(abs(cf.t(end)), eps));
    if ~all(ok)
        error('sc_displacement:GridMismatch', ...
            '%d output instants are not force samples.', nnz(~ok));
    end
    F   = cf.F(:, idx);                       % [n_c x n_t], sparse
    act = full(any(F ~= 0, 1));
    du  = zeros(size(Pc, 1), numel(t));
    if ~any(act), return; end

    Pb = Pc(:, 1:n_bnd);
    Nb = full(N * Pb);                        % [n_c x n_bnd]
    dq = -R_res * (Nb' * full(F(:, act)));    % [n_bnd x n_active]
    du(:, act) = Pb * dq;
end
