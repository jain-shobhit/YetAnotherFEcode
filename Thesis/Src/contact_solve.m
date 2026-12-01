function [fa, act, cache] = contact_solve(pen, k_pen, Scomp, cache)
%CONTACT_SOLVE Contact force and the active set consistent with it.
%
%   [fa, act] = CONTACT_SOLVE(pen, k_pen, Scomp)
%   [fa, act, cache] = CONTACT_SOLVE(pen, k_pen, Scomp, cache)
%
% INPUT
%   pen    [n_c x 1] penetration N*q - gap, positive where a constraint is
%          violated
%   k_pen  [n_c x 1] penalty stiffness per constraint
%   Scomp  [n_c x n_c] contact compliance, or [] for the plain penalty law
%   cache  optional, the factor cache of this contact problem (see
%          contact_factor). Without it every call factorises from scratch,
%          with the same result.
%
% OUTPUT
%   fa     [nnz(act) x 1] force on the ACTIVE constraints only
%   act    [n_c x 1] logical active set, matching fa in length
%   cache  updated cache, to be passed back on the next call
%
% Shared by every integrator so that the force, the tangent and the residual
% can never disagree about which constraints are touching. It was a nested
% function of TransientSolverOde until the Newmark path needed the same
% answer; the body below is unchanged.
    % Without the compliance correction each constraint is
    % independent: it is active where the penetration is positive,
    % and the force is k*p. That is the plain penalty law.
    %
    % With the correction the constraints are COUPLED, because the
    % interface deforms under the contact load and that deformation
    % is felt by the neighbours. The penetration a spring actually
    % sees is then
    %
    %       p_true = p - S*f
    %
    % and activity has to be decided on p_true, not on p. Deciding
    % it on p and then solving the coupled system on that set is
    % what a first version of this did, and it is WRONG in a way
    % that is expensive rather than merely inaccurate: a node
    % entering the set changes the matrix being inverted, so every
    % activation makes the force on all the other nodes jump. On the
    % 3D model that was a 24% discontinuity at every event, and
    % ode15s restarted at each one - the run went from 10 seconds to
    % over twenty minutes without finishing.
    %
    % Iterating the set to consistency removes the discontinuity:
    % measured, the largest jump between adjacent samples falls from
    % 23.6% of the force scale to 0.34%, which is just the sampling
    % of a continuous curve. Since diag(1/k)+S is positive definite
    % the complementarity problem has a unique solution and the loop
    % settles in a handful of sweeps: 1.23 on average with ode15s on
    % the first 3D case, 1.45-1.76 (max 5, never the budget) with
    % Newmark at 1 ns on the two-gap case, so the correction costs
    % little more than the single solve it replaces. The counters
    % below are how those figures were obtained.
    % Sweep statistics, kept across calls so a whole integration can be
    % summarised afterwards. The "1.23 iterations on average" figure above is
    % exactly this measurement; keeping the counter in the function means it
    % can be re-measured on any run instead of being quoted from memory.
    %   contact_solve('reset')   clears the counters
    %   s = contact_solve('stats') returns them
    % The factorisation counters of contact_factor are reset and reported with
    % these, so one query gives the whole picture of a run.
    persistent stats
    if isempty(stats), stats = fresh_stats(); end
    if nargin == 1 && ischar(pen)
        act = [];  cache = [];
        switch lower(pen)
            case 'reset'
                stats = fresh_stats();  contact_factor('reset');  fa = [];
            case 'stats'
                fa = stats;
                fs = contact_factor('stats');
                fa.factorisations = fs.factorisations;
                fa.factor_hits    = fs.hits;
                fa.n_a_mean       = fs.n_a_sum / max(fs.factorisations, 1);
            otherwise, error('contact_solve:BadQuery', 'Unknown query ''%s''.', pen);
        end
        return
    end
    if nargin < 4, cache = []; end

    act = pen > 0;
    if isempty(Scomp)
        fa = k_pen(act) .* pen(act);
        return
    end

    % WHERE THE SWEEPS START. The first guess used to be pen > 0, but pen is
    % the penetration WITHOUT the correction, which overstates the true one
    % (by several times at few CC modes): many nodes started active only to be
    % dropped one sweep later, each sweep paying a new factorisation. The set
    % of the previous call is almost always already the answer, so it is tried
    % first. The complementarity problem has a unique solution (diag(1/k)+S
    % is positive definite), so the set reached, and with it fa, is the same
    % whichever start is used. Should the warm start ever fail to settle, the
    % sweeps are rerun from pen > 0 as before.
    %
    % Nothing pushed in means f = 0: without contact the loop is skipped.
    BUDGET = 40;
    n_sweep   = 0;
    converged = false;
    fa = zeros(0, 1);
    if ~any(act)
        converged = true;  n_sweep = 1;
        starts = {};
    elseif isstruct(cache) && isfield(cache, 'last_act') && ...
            numel(cache.last_act) == numel(pen) && any(cache.last_act) && ...
            ~isequal(cache.last_act, act)
        starts = {cache.last_act, act};
    else
        starts = {act};
    end

    for i_start = 1:numel(starts)
        act = starts{i_start};
        for sweep = 1:BUDGET
            n_sweep = n_sweep + 1;
            if any(act)
                [F, cache] = contact_factor(act, k_pen, Scomp, cache);
                fa = contact_factor('solve', F, pen(act));
            else
                fa = zeros(0, 1);
            end

            % f is zero off the active set, so only those columns of S need to
            % enter the product. With the dense product this one line was half
            % the integration time on the fine mesh (S is 1 GB at n_c = 11240,
            % read in full on every sweep). Measured at n_c = 11240: S*f with f
            % sparse touches the active columns without copying them and wins
            % up to n_a ~ n_c/5 (x20 at n_a = 100, x4 at 500), beyond which the
            % multithreaded dense product is faster again. S(:,act)*fa is never
            % worth it: the column copy costs more than the full product.
            % On a small interface (the coarse mesh, n_c = 232) the dense
            % product costs nothing and building the sparse vector is the
            % larger cost, hence the floor on n_c.
            % The result differs from the dense one by rounding only, and it
            % decides activity alone: fa comes from the factor of the final set.
            n_a = numel(fa);
            if n_a == 0
                p_true = pen;
            elseif numel(pen) >= 2000 && n_a <= numel(pen) / 5
                p_true = pen - Scomp * sparse(find(act), 1, fa, numel(pen), 1);
            else
                f_full = zeros(numel(pen), 1);
                f_full(act) = fa;
                p_true = pen - Scomp * f_full;
            end

            act_new = act;
            idx = find(act);
            act_new(idx(fa <= 0)) = false;         % pulled, so not touching
            act_new(~act & p_true > 0) = true;     % pushed in by a neighbour
            if isequal(act_new, act), converged = true; break; end
            act = act_new;
        end
        if converged, break; end
    end

    if ~converged
        % Did not settle in the sweep budget (a degenerate active set
        % can cycle). Return a force CONSISTENT with the final act -
        % solving on it and dropping any pulling node - so that fa and
        % act always match in length. Omitting this is what let a stale
        % fa reach the caller and crash the state-space product.
        if any(act)
            [F, cache] = contact_factor(act, k_pen, Scomp, cache);
            fa = contact_factor('solve', F, pen(act));
            keep = fa > 0;
            if ~all(keep)
                idx = find(act);
                act(idx(~keep)) = false;
                fa = fa(keep);
            end
        else
            fa = zeros(0, 1);
        end
    end
    if isstruct(cache), cache.last_act = act; end   % warm start of the next call

    % Calls with nothing touching settle trivially in one sweep and would
    % swamp the average with free flight, so they are counted apart: the
    % question the statistics answer is how hard the active set is to find
    % WHEN there is contact.
    in_contact = any(act) || any(pen > 0);
    stats.calls = stats.calls + 1;
    if in_contact
        stats.calls_contact  = stats.calls_contact + 1;
        stats.sweeps_contact = stats.sweeps_contact + n_sweep;
        stats.max_sweeps     = max(stats.max_sweeps, n_sweep);
        stats.hist(min(n_sweep, BUDGET)) = stats.hist(min(n_sweep, BUDGET)) + 1;
        stats.budget_hits    = stats.budget_hits + ~converged;
    end
end

function s = fresh_stats()
    s = struct('calls', 0, 'calls_contact', 0, 'sweeps_contact', 0, ...
               'max_sweeps', 0, 'budget_hits', 0, 'hist', zeros(1, 40));
end
