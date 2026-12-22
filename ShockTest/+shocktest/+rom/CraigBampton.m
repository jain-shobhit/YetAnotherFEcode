classdef CraigBampton < shocktest.rom.ComponentModeSynthesis
    %CRAIGBAMPTON Fixed-interface component mode synthesis on the contact DOFs.
    %
    %   rom = shocktest.rom.CraigBampton(model, contact, nModes)
    %
    % Basis: static constraint modes of the interface DOFs (unit displacement
    % of one interface DOF, the others held) plus nModes normal modes of the
    % structure with the interface clamped. The first nBnd coordinates are
    % the interface displacements. Reduced size nBnd + nModes.
    %
    % As for Rubin, the constructor computes the normal modes only: the
    % constraint modes are built when the CB model itself is simulated. An
    % InterfaceReduction asks for the columns it keeps.

    properties (Access = private)
        Phi                 % fixed-interface modes, on the interior DOFs
        in                  % interior DOFs
        dK                  % factor of the interior stiffness
    end

    methods
        function obj = CraigBampton(model, contact, nModes)
            t0 = tic;
            obj.initInterface(model, contact, nModes);
            obj.in  = setdiff(1:size(model.K, 1), obj.bndDofs);
            obj.Phi = shocktest.rom.ReducedModel.normalModes( ...
                          model.K(obj.in, obj.in), model.M(obj.in, obj.in), nModes);
            obj.nReduced    = obj.nBnd + nModes;
            obj.built       = false;
            obj.setupTime   = toc(t0);
            obj.offlineTime = obj.setupTime;
            fprintf('Craig-Bampton: %d interface DOFs + %d modes = %d coordinates (modes: %.1f s)\n', ...
                    obj.nBnd, nModes, obj.nReduced, obj.setupTime);
        end

        function U = interfaceBasis(obj, Xb)
            % One static solve per column: interface displacements Xb imposed.
            obj.prepareInterface();
            b = obj.bndDofs;
            U = zeros(size(obj.fe.K, 1), size(Xb, 2));
            U(b, :)      = Xb;
            U(obj.in, :) = -(obj.dK \ full(obj.fe.K(obj.in, b) * Xb));
        end

        function U = modalBasis(obj)
            U = zeros(size(obj.fe.K, 1), obj.nModes);
            U(obj.in, :) = obj.Phi;
        end
    end

    methods (Access = protected)
        function prepareBasis(obj)
            Kii = obj.fe.K(obj.in, obj.in);
            obj.dK = decomposition((Kii + Kii') / 2, 'chol');
        end

        function build(obj)
            % BUILD Full basis and reduced matrices.
            t0 = tic;
            K = obj.fe.K;
            n = size(K, 1);  nb = obj.nBnd;  b = obj.bndDofs;

            P = zeros(n, nb + obj.nModes);
            P(b, 1:nb)           = eye(nb);
            P(obj.in, 1:nb)      = -(K(obj.in, obj.in) \ full(K(obj.in, b)));   % constraint modes
            P(obj.in, nb+1:end)  = obj.Phi;
            obj.P = P;
            obj.project();
            obj.offlineTime = obj.setupTime + toc(t0);
            fprintf('Craig-Bampton: full basis built (%.1f s)\n', toc(t0));
        end
    end
end
