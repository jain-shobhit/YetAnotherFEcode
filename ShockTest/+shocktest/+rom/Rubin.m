classdef Rubin < shocktest.rom.ComponentModeSynthesis
    %RUBIN Free-interface component mode synthesis (Rubin) on the contact DOFs.
    %
    %   rom = shocktest.rom.Rubin(model, contact, nModes)
    %
    %   model    assembled shocktest.Model (damping already set)
    %   contact  shocktest.ContactSet: its DOFs form the interface
    %   nModes   retained free-interface normal modes
    %
    % Basis: residual attachment modes of the interface DOFs plus nModes
    % mass-normalised normal modes, changed so that the first nBnd
    % coordinates are the interface displacements, then each column scaled
    % to unit modal mass. Reduced size nBnd + nModes.
    %
    % The constructor computes the normal modes only. The full basis, dense
    % and large on a fine interface, is built the first time P, M, K or C is
    % read, i.e. when the Rubin model itself is simulated. An
    % InterfaceReduction never reads them: it asks for the columns it keeps.

    properties (SetAccess = private)
        scale               % column scaling of the full basis
    end

    properties (Access = private)
        Phi                 % normal modes, unit modal mass
        w2                  % [rad^2/s^2] their squared frequencies
        dK                  % factor of the stiffness
        dG                  % factor of the residual flexibility at the interface
    end

    methods
        function obj = Rubin(model, contact, nModes)
            t0 = tic;
            obj.initInterface(model, contact, nModes);
            [obj.Phi, obj.w2] = shocktest.rom.ReducedModel.normalModes(model.K, model.M, nModes);
            obj.nReduced    = obj.nBnd + nModes;
            obj.built       = false;
            obj.setupTime   = toc(t0);
            obj.offlineTime = obj.setupTime;
            fprintf('Rubin: %d interface DOFs + %d modes = %d coordinates (modes: %.1f s)\n', ...
                    obj.nBnd, nModes, obj.nReduced, obj.setupTime);
        end

        function U = interfaceBasis(obj, Xb)
            % One static solve per column: loads Y that give the interface
            % displacements Xb through the residual flexibility.
            obj.prepareInterface();
            b = obj.bndDofs;
            Y = obj.dG \ Xb;
            F = zeros(size(obj.Phi, 1), size(Xb, 2));
            F(b, :) = Y;
            U = obj.dK \ F - obj.Phi * ((obj.Phi(b, :)' * Y) ./ obj.w2);
        end

        function U = modalBasis(obj)
            U = obj.Phi - obj.interfaceBasis(obj.Phi(obj.bndDofs, :));
            U = U ./ sqrt(sum(U .* (obj.fe.M * U), 1));
        end
    end

    methods (Access = protected)
        function prepareBasis(obj)
            % PREPAREBASIS Factors used by interfaceBasis. The attachment modes are
            % computed a block at a time, keeping their interface rows only.
            K = obj.fe.K;  n = size(K, 1);
            b = obj.bndDofs;  nb = obj.nBnd;
            obj.dK = decomposition((K + K') / 2, 'chol');
            Phib = obj.Phi(b, :);
            G  = zeros(nb);
            nJ = obj.blockWidth(n);
            for j0 = 1:nJ:nb
                J = j0 : min(j0 + nJ - 1, nb);
                F = zeros(n, numel(J));
                F(sub2ind(size(F), b(J)', 1:numel(J))) = 1;
                U = obj.dK \ F;
                G(:, J) = U(b, :);
            end
            G = G - Phib * (Phib' ./ obj.w2);
            obj.dG = decomposition((G + G') / 2, 'chol');
        end

        function build(obj)
            % BUILD Full basis and reduced matrices (about five dense n x r arrays at the peak).
            t0 = tic;
            M = obj.fe.M;  K = obj.fe.K;
            n = size(K, 1);  nb = obj.nBnd;  m = obj.nModes;

            % Residual attachment modes: static response to a unit load on each
            % interface DOF, minus the part already carried by the modes
            Fb  = sparse(obj.bndDofs, 1:nb, 1, n, nb);
            Psi = K \ Fb;
            Psi = Psi - obj.Phi * (diag(1 ./ obj.w2) * (obj.Phi' * Fb));

            % Interface displacements as the first nb coordinates
            T1  = [Psi, obj.Phi];
            T1b = T1(obj.bndDofs, :);
            iBB = inv(T1b(:, 1:nb));
            T2  = [iBB, -iBB * T1b(:, nb+1:end);
                   zeros(m, nb), eye(m)];
            P = T1 * T2;

            % Unit modal mass per column: interface displacements and modal
            % amplitudes become commensurable, the span does not change
            d = sqrt(full(sum(P .* (M * P), 1)));
            obj.scale = d(:);
            obj.P = P ./ d;
            obj.project();
            obj.offlineTime = obj.setupTime + toc(t0);
            fprintf('Rubin: full basis built (%.1f s)\n', toc(t0));
        end
    end
end
