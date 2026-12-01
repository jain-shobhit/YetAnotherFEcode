function [N_run, Scomp] = reduced_contact_operator(N, Pc, rom, n_cc, ir_info)
%REDUCED_CONTACT_OPERATOR Contact operator and compliance in the solved coordinates.
%
%   [N_run, Scomp] = REDUCED_CONTACT_OPERATOR(N, Pc, rom, n_cc, ir_info)
%
%   N        [n_c x n_free] physical contact operator (contact.N)
%   Pc       basis from the reduced coordinates to the constrained DOFs
%   rom      ROM object; only rom.n_bnd is read, and only when n_cc > 0
%   n_cc     number of CC modes, 0 without interface reduction
%   ir_info  info of interface_reduction (T, R_res); ignored when n_cc = 0
%
%   N_run    N*Pc, times the interface transformation T when n_cc > 0
%   Scomp    compliance of the truncated interface content on the contact
%            constraints (static correction), [] when there is none
%
% Both belong to the reduced model and depend on nothing that changes during
% the integration, so they are built once and counted in the offline time.
%
% See also RUN_ROM_SWEEP, INTERFACE_REDUCTION.

    N_run = N * Pc;

    % Compliance of the interface content removed by the truncation, mapped onto
    % the contact constraints: one row and column per constraint. Only the CMS
    % models have an interface partition (MT and MC carry no n_bnd), and only
    % they can be interface-reduced, so everything below is gated on n_cc.
    Scomp = [];
    if n_cc > 0
        % Operator mapping the ROM's INTERFACE coordinates onto the constraints,
        % captured before the CC reduction is applied to it. It is the right map
        % for the compliance: R_res comes out of the interface pencil, so it
        % lives in the ROM's interface coordinates, which for a scaled basis
        % such as Rubin's are NOT the physical ones. Using the physical contact
        % operator here silently produced a compliance twelve orders of
        % magnitude too small.
        Nb_rom = N_run(:, 1:rom.n_bnd);

        % Right-multiplication by the interface transformation. Taken from the
        % reduction rather than assumed block diagonal: after refinement it is
        % not, so N_run(:,1:n_bnd)*Phi_CC would drop the coupling block.
        N_run = N_run * ir_info.T;

        if isfield(ir_info, 'R_res') && ~isempty(ir_info.R_res)
            Scomp = compliance_on_constraints(Nb_rom, ir_info.R_res);
        end
    end
end

% =====================================================================
function S = compliance_on_constraints(Nb, R)
%COMPLIANCE_ON_CONSTRAINTS S = Nb*R*Nb', without the products when Nb is diagonal-like.
%
% On every contact model so far each constraint reads ONE interface coordinate:
% N(:, dofs) is a signed permutation, and N*Pc(:, 1:n_bnd) keeps one entry per
% row - unit for CB, 1/d_i for the scaled Rubin basis. Then
%
%       S(i,j) = s_i * R(p_i, p_j) * s_j
%
% which is a gather instead of two dense n^3 products: 0.4 s against 21 s at the
% fine mesh interface (n_c = 11240), and the same bits when the pattern is
% exact (verified). Rubin's Pc carries inv(T1_bb)*T1_bb, i.e. the identity up to
% roundoff, so its off-pattern entries are rounding noise of order 1e-16; they
% are dropped below a relative 1e-10 and the general product is used whenever
% anything larger is found.
    TOL = 1e-10;
    [n_c, n_b] = size(Nb);
    [top2, idx] = maxk(abs(Nb), 2, 2);           % [n_c x 2], largest two per row
    p = idx(:, 1);
    s = full(Nb(sub2ind([n_c n_b], (1:n_c)', p)));
    off = top2(:, min(2, n_b));
    if n_b > 1 && any(off > TOL * abs(s))
        fprintf('  [SC] contact operator is not one entry per row (max off/diag %.1e): dense product\n', ...
            max(off ./ abs(s)));
        S = full(Nb * R * Nb');
    else
        S = s .* R(p, p) .* s.';
    end
    S = (S + S') / 2;
end
