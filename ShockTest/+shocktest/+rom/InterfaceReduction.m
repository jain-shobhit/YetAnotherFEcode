classdef InterfaceReduction < shocktest.rom.ReducedModel
    %INTERFACEREDUCTION Secondary reduction of the interface of a CB or Rubin model.
    %
    %   ir = shocktest.rom.InterfaceReduction(base, nL)
    %   ir = shocktest.rom.InterfaceReduction(base, nL, 'StaticCorrection', true)
    %
    %   base   shocktest.rom.CraigBampton or shocktest.rom.Rubin
    %   nL     characteristic-constraint (CC) modes kept, 1..base.nBnd
    %
    % StaticCorrection puts the truncated CC modes back as a quasi-static
    % compliance in series with the contact springs (IR+SC). It adds no state,
    % changes the contact law and the recovered displacements. Default false.
    %
    % CC modes are the lowest modes of the whole interface (eigenvectors of its
    % Guyan pencil), so a mode may involve several walls. They replace the
    % interface block of the base basis: reduced size nL + base.nModes. Only
    % these columns are built, never the full basis of the base model.

    properties (SetAccess = private)
        base                % the CB or Rubin model reduced here
        nL                  % CC modes kept
        Phi                 % CC modes, as interface displacements [nBnd x nL]
        fCC                 % [Hz] frequencies of the kept CC modes
        Rres = []           % residual flexibility of the truncated CC modes (SC)
    end

    properties (Constant, Access = private)
        DENSE_LIMIT = 500   % interface size up to which eig replaces eigs
    end

    methods
        function obj = InterfaceReduction(base, nL, varargin)
            p = inputParser;
            addParameter(p, 'StaticCorrection', false);
            parse(p, varargin{:});
            if ~isa(base, 'shocktest.rom.ComponentModeSynthesis')
                error('IR:Base', 'The base model must be CraigBampton or Rubin.');
            end
            nb = base.nBnd;
            if nL < 1 || nL > nb
                error('IR:nL', 'nL = %d out of range: 1 to nBnd = %d.', nL, nb);
            end

            base.prepareInterface();
            pen = base.pencil;
            t0 = tic;
            obj.base = base;
            obj.fe   = base.fe;

            if cholFails(pen.M)
                error('IR:Mbb', 'The interface mass of the pencil is not positive definite.');
            end
            [obj.Phi, w2] = ccModes(pen.K, pen.M, nL, obj.DENSE_LIMIT);
            obj.nL  = nL;
            obj.fCC = sqrt(max(w2, 0)) / (2*pi);
            if p.Results.StaticCorrection && obj.nL < nb
                obj.Rres = residualFlexibility(pen.K, obj.Phi);
            end

            obj.P = [base.interfaceBasis(obj.Phi), base.modalBasis()];
            obj.project();
            obj.offlineTime = base.interfaceTime + toc(t0);

            sc = '';  if ~isempty(obj.Rres), sc = ' + static correction'; end
            fprintf('Interface reduction%s: %d of %d interface DOFs, CC %.3g - %.3g Hz\n', ...
                    sc, obj.nL, nb, obj.fCC(1), obj.fCC(end));
        end

        % --- Interface used by Simulation ---------------------------------
        function [N, S] = projectContact(obj, contact)
            % PROJECTCONTACT N*P and, with SC, the compliance of the truncated CC modes.
            N = contact.N * obj.P;
            S = [];
            if ~isempty(obj.Rres)
                S = complianceOnConstraints(contact.N(:, obj.base.bndDofs), obj.Rres);
            end
        end

        function u = recover(obj, q, force, t, contact)
            % RECOVER With SC, adds the deflection of the truncated CC modes
            % under the contact force; without it the contact nodes would sit
            % p_ROM inside the wall instead of f/k.
            u = obj.toPhysical(q);
            if isempty(obj.Rres), return; end
            [ok, idx] = ismembertol(t, force.t, 1e-6, 'DataScale', max(abs(force.t(end)), eps));
            if ~all(ok)
                error('IR:Grid', 'The force sampling must divide the output spacing.');
            end
            F   = force.F(:, idx);
            act = full(any(F ~= 0, 1));
            if ~any(act), return; end
            Nb = contact.N(:, obj.base.bndDofs);
            u(:, act) = u(:, act) - obj.base.interfaceBasis(obj.Rres * full(Nb' * F(:, act)));
        end
    end
end

% =====================================================================
function bad = cholFails(A)
    [~, bad] = chol(A);
    bad = bad > 0;
end

function R = residualFlexibility(Kbb, Phi)
% Flexibility of the interface left out by the CC modes Phi:
% R = X'X with X = (I - QQ')/L, Kbb = LL', Q orthonormal basis of L'*Phi.
    nb = size(Kbb, 1);
    [L, p] = chol(Kbb, 'lower');
    if p > 0
        error('IR:Kbb', 'The interface stiffness of the pencil is not positive definite.');
    end
    [Q, ~] = qr(L' * Phi, 0);
    X = (eye(nb) - Q * Q') / L;
    R = X' * X;
end

function S = complianceOnConstraints(Nb, R)
% S = Nb*R*Nb'. When each constraint reads one interface DOF (one entry per
% row of Nb) it reduces to a gather.
    if all(sum(Nb ~= 0, 2) == 1)
        [row, p, s] = find(Nb);
        p(row) = p;  s(row) = s;
        S = s(:) .* R(p, p) .* s(:).';
    else
        S = full(Nb * R * Nb');
    end
    S = (S + S') / 2;
end

function [Phi, w2] = ccModes(K, M, nL, denseLimit)
% Lowest nL modes of the pencil, ascending, unit modal mass.
    n = size(K, 1);
    if n <= denseLimit || nL >= n
        [V, D] = eig(K, M, 'chol');
        [w2All, idx] = sort(real(diag(D)), 'ascend');
        V = real(V(:, idx));
        Phi = V(:, 1:nL);
        w2  = w2All(1:nL);
    else
        [V, D] = eigs(K, M, nL, 'smallestabs');
        [w2, idx] = sort(real(diag(D)), 'ascend');
        Phi = real(V(:, idx));
    end
    for i = 1:size(Phi, 2)
        nrm = sqrt(Phi(:, i)' * M * Phi(:, i));
        if nrm > 0, Phi(:, i) = Phi(:, i) / nrm; end
    end
end
