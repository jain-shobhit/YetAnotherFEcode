classdef PenaltyContact < handle
    %PENALTYCONTACT Penalty contact law in the solved coordinates.
    %
    %   law = shocktest.PenaltyContact(N, gap, k, S)
    %   [fa, act]           = law.solve(N*q - gap)
    %   [F, Keff, act, fa]  = law.tangent(q, K)
    %
    % Plain law (S = []): each constraint is independent, f = k*p where p > 0.
    % With a compliance S (static correction of a reduced interface) the
    % springs see p - S*f, so the constraints couple and the active set is
    % iterated to consistency. Factors of A = diag(1/k) + S(act,act) and the
    % last tangent are cached, since they depend on the active set only.
    %
    % One object per integration: the cache belongs to one (N, k, S).

    properties (SetAccess = private)
        N, Nt, gap, k, S
    end

    properties (Access = private)
        sets    = {}    % last two active sets with a factor, newest first
        factors = {}
        keffAct = []    % active set of the cached tangent
        Keff    = []
        lastAct = []    % converged set of the previous call (warm start)
    end

    properties (Constant, Access = private)
        N_SMALL = 32    % below this mldivide is used (bit-identical to the original)
        MAX_SWEEPS = 40
    end

    methods
        function obj = PenaltyContact(N, gap, k, S)
            if nargin < 4, S = []; end
            if isscalar(k), k = k * ones(numel(gap), 1); end
            obj.N = N;  obj.Nt = N';  obj.gap = gap(:);  obj.k = k(:);  obj.S = S;
        end

        function [fa, act] = solve(obj, pen)
            % SOLVE Force on the active constraints and the active set.
            act = pen > 0;
            if isempty(obj.S)
                fa = obj.k(act) .* pen(act);
                return
            end

            fa = zeros(0, 1);
            converged = ~any(act);
            if converged
                starts = {};
            elseif numel(obj.lastAct) == numel(pen) && any(obj.lastAct) && ~isequal(obj.lastAct, act)
                starts = {obj.lastAct, act};    % previous set is usually the answer
            else
                starts = {act};
            end

            for i = 1:numel(starts)
                act = starts{i};
                for sweep = 1:obj.MAX_SWEEPS
                    if any(act)
                        fa = obj.applyInverse(obj.factor(act), pen(act));
                    else
                        fa = zeros(0, 1);
                    end
                    pTrue = pen - obj.complianceTimes(act, fa, numel(pen));
                    actNew = act;
                    idx = find(act);
                    actNew(idx(fa <= 0)) = false;       % pulling: release
                    actNew(~act & pTrue > 0) = true;    % pushed in by neighbours
                    if isequal(actNew, act), converged = true; break; end
                    act = actNew;
                end
                if converged, break; end
            end

            if ~converged && any(act)
                % Cycling set: return a force consistent with the final set.
                fa = obj.applyInverse(obj.factor(act), pen(act));
                keep = fa > 0;
                idx = find(act);
                act(idx(~keep)) = false;
                fa = fa(keep);
            elseif ~converged
                fa = zeros(0, 1);
            end
            obj.lastAct = act;
        end

        function [F, Keff, act, fa] = tangent(obj, q, K)
            % TANGENT Contact force on the structure and d(K*q + F)/dq.
            [fa, act] = obj.solve(obj.N*q - obj.gap);
            if ~any(act)
                F = zeros(size(K, 1), 1);
                Keff = K;
                return
            end
            F = obj.Nt(:, act) * fa;
            if isequal(obj.keffAct, act)
                Keff = obj.Keff;
                return
            end
            if isempty(obj.S)
                Keff = K + obj.Nt(:, act) * (obj.k(act) .* obj.N(act, :));
            else
                Keff = K + obj.Nt(:, act) * obj.applyInverse(obj.factor(act), obj.N(act, :));
            end
            obj.keffAct = act;
            obj.Keff = Keff;
        end
    end

    methods (Access = private)
        function F = factor(obj, act)
            % FACTOR Cholesky factor of diag(1/k) + S on the active set (cached).
            for i = 1:numel(obj.sets)
                if isequal(obj.sets{i}, act), F = obj.factors{i}; return; end
            end
            A = obj.S(act, act);
            n = size(A, 1);
            A(1:n+1:end) = A(1:n+1:end) + (1 ./ obj.k(act)).';
            if n < obj.N_SMALL
                F = struct('R', [], 'A', A);
            else
                [R, notPd] = chol(A);
                if notPd > 0
                    error('PenaltyContact:NotPD', 'diag(1/k) + S is not positive definite.');
                end
                F = struct('R', R, 'A', []);
            end
            obj.sets    = [{act}, obj.sets(1:min(end, 1))];
            obj.factors = [{F},   obj.factors(1:min(end, 1))];
        end

        function Sf = complianceTimes(obj, act, fa, nC)
            % COMPLIANCETIMES S*f with f zero off the active set.
            % A sparse f pays off on large interfaces with few active nodes.
            nA = numel(fa);
            if nA == 0
                Sf = 0;
            elseif nC >= 2000 && nA <= nC/5
                Sf = obj.S * sparse(find(act), 1, fa, nC, 1);
            else
                f = zeros(nC, 1);
                f(act) = fa;
                Sf = obj.S * f;
            end
        end
    end

    methods (Static, Access = private)
        function x = applyInverse(F, b)
            if isempty(F.R)
                x = F.A \ b;
            else
                x = linsolve(F.R, linsolve(F.R, b, struct('UT', true, 'TRANSA', true)), ...
                             struct('UT', true));
            end
        end
    end
end
