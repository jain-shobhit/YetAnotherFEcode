classdef GeneralizedAlpha < shocktest.solver.TransientSolver
    %GENERALIZEDALPHA Fixed-step generalized-alpha integrator with penalty contact.
    %
    %   s = shocktest.solver.GeneralizedAlpha(h, 'RhoInf', 0.6, 'Tolerance', 1e-6)
    %   s = shocktest.solver.GeneralizedAlpha(h, 'Verbose', false)   % no progress lines
    %
    % Chung-Hulbert parameters from the spectral radius at infinity RhoInf
    % (1 = no numerical damping). Each step is solved by Newton on
    %   r = M*qdd + C*qd + K*q + F_contact(q) - F(t),
    % with convergence on norm(r) relative to the sum of the norms of its
    % terms. Coefficients and update formulas follow YaFEc's GeneralizedAlpha.
    %
    % Newton convergence says the step is solved, not that h is small enough:
    % choose h so that a contact event spans at least ~12 steps.

    properties
        TimeStep
        RhoInf        = 0.6
        Tolerance     = 1e-6
        MaxIterations = 25
    end

    methods
        function obj = GeneralizedAlpha(h, varargin)
            p = inputParser;
            addParameter(p, 'RhoInf', obj.RhoInf, @(x) x > 0 && x <= 1);
            addParameter(p, 'Tolerance', obj.Tolerance);
            addParameter(p, 'MaxIterations', obj.MaxIterations);
            shocktest.solver.TransientSolver.addCommon(p);
            parse(p, varargin{:});
            obj.parseCommon(p);
            obj.TimeStep      = h;
            obj.RhoInf        = p.Results.RhoInf;
            obj.Tolerance     = p.Results.Tolerance;
            obj.MaxIterations = p.Results.MaxIterations;
        end

        function [qOut, force] = integrate(obj, sys, tOut, forceStride)
            h = obj.TimeStep;
            tOut = tOut(:)';
            nOut = numel(tOut);
            ratio = (tOut(min(2, nOut)) - tOut(1)) / h;
            if abs(ratio - round(ratio)) > 1e-9
                error('GeneralizedAlpha:Grid', 'The time step must divide the output spacing.');
            end
            if nargin < 4 || isempty(forceStride), forceStride = max(1, round(ratio)); end

            % Scheme coefficients
            ri  = obj.RhoInf;
            am  = (2*ri - 1) / (ri + 1);
            af  = ri / (ri + 1);
            gam = 0.5 + af - am;
            bet = 0.25 * (gam + 0.5)^2;
            betaP  = h^2 * bet * (1 - af) / (1 - am);
            gammaP = gam * h * (1 - af) / (1 - am);

            M = sys.M;  K = sys.K;  C = sys.C;
            n = size(K, 1);
            law = shocktest.PenaltyContact(sys.N, sys.gap, sys.k, sys.S);
            fExt = @(t) sys.F * sys.profile(t);

            % Initial acceleration from equilibrium at t = 0
            q = sys.q0;  qd = sys.qd0;
            F0  = law.tangent(q, K);
            rhs = fExt(0) - C*qd - K*q - F0;
            if norm(rhs) == 0, qdd = zeros(n, 1); else, qdd = M \ rhs; end
            a = qdd;

            % Contact force samples (active constraints only)
            nStep = round(tOut(end) / h);
            nF = floor(nStep / forceStride) + 1;
            fRow = cell(nF, 1);  fVal = cell(nF, 1);
            [fa, act] = law.solve(sys.N*q - sys.gap);
            fRow{1} = find(act);  fVal{1} = fa(:);
            iF = 2;

            qOut = zeros(n, nOut);
            qOut(:, 1) = q;
            iOut = 2;
            nCapped = 0;
            nIt = 0;
            obj.progressStart(nStep*h, sprintf('GeneralizedAlpha: %d DOFs, %d steps of %.3g s', ...
                                               n, nStep, h));

            for s = 1:nStep
                tc = s * h;

                % Prediction
                qdN = qd + h*(1 - gam)*a;
                qN  = q + h*qd + (0.5 - bet)*h^2*a;
                aN  = (af*qdd - am*a) / (1 - am);
                qN  = qN  + h^2*bet*aN;
                qdN = qdN + h*gam*aN;
                qddN = zeros(n, 1);

                % Newton correction on the acceleration
                it = 0;
                while true
                    [Fc, Keff, act, fa] = law.tangent(qN, K);
                    fI = M*qddN;  fD = C*qdN;  fE = K*qN;  fX = fExt(tc);
                    r  = fI + fD + fE + Fc - fX;
                    c0 = norm(fI) + norm(fD) + norm(fE) + norm(Fc) + norm(fX);
                    if c0 == 0, c0 = 1; end
                    if norm(r)/c0 < obj.Tolerance, nIt = nIt + it; break; end
                    it = it + 1;
                    if it > obj.MaxIterations, nCapped = nCapped + 1; nIt = nIt + it - 1; break; end
                    Da = -((M + gammaP*C + betaP*Keff) \ r);
                    qN   = qN   + betaP*Da;
                    qdN  = qdN  + gammaP*Da;
                    qddN = qddN + Da;
                end

                a = aN + qddN*(1 - af)/(1 - am);
                q = qN;  qd = qdN;  qdd = qddN;

                if mod(s, forceStride) == 0 && iF <= nF
                    fRow{iF} = find(act);  fVal{iF} = fa(:);
                    iF = iF + 1;
                end
                if iOut <= nOut && abs(tc - tOut(iOut)) < 0.5*h
                    qOut(:, iOut) = q;
                    iOut = iOut + 1;
                end
                if obj.progressDue(tc)
                    obj.progress(tc, sprintf('%.2f Newton it/step | %d in contact', ...
                                             nIt/s, nnz(act)));
                end
            end
            obj.progressEnd(sprintf('%.2f Newton it/step', nIt/max(nStep, 1)));

            if nCapped > 0
                warning('GeneralizedAlpha:Newton', ...
                    '%d of %d steps hit the iteration cap: reduce the time step.', nCapped, nStep);
            end

            nGot = iF - 1;
            cols = repelem((1:nGot)', cellfun(@numel, fRow(1:nGot)));
            force.t = (0:nGot-1) * forceStride * h;
            force.F = sparse(vertcat(fRow{1:nGot}), cols, vertcat(fVal{1:nGot}), ...
                             numel(sys.gap), nGot);
        end
    end
end
