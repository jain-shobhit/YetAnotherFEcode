classdef MilmanChu < shocktest.rom.ReducedModel
    %MILMANCHU Normal modes enriched with one static vector per contact DOF.
    %
    %   rom = shocktest.rom.MilmanChu(model, contact, nModes)
    %
    % Basis: nModes normal modes plus the static response to a unit load on
    % each interface DOF, computed with the penalty springs closed on all
    % interface DOFs (the stiffness the contact will see). The whole set is
    % made mass-orthonormal; vectors that turn out dependent are dropped.
    % Reduced size up to nModes + nBnd.

    properties (SetAccess = private)
        nModes
        nStatic             % static vectors kept after orthonormalisation
    end

    methods
        function obj = MilmanChu(model, contact, nModes)
            t0 = tic;
            obj.fe = model;
            obj.nModes = nModes;
            M = model.M;  K = model.K;  n = size(K, 1);
            b = contact.bndDofs(:);  nb = numel(b);

            Phi = shocktest.rom.ReducedModel.normalModes(K, M, nModes);

            % Static vectors with the interface closed by the penalty springs
            Ksp = contact.N' * spdiags(contact.stiffness(:), 0, contact.nConstraints, ...
                                       contact.nConstraints) * contact.N;
            Psi = (K + Ksp) \ sparse(b, 1:nb, 1, n, nb);

            obj.P = shocktest.rom.ReducedModel.massOrthonormalise([Phi, full(Psi)], M);
            obj.nStatic = size(obj.P, 2) - nModes;
            obj.project();
            obj.offlineTime = toc(t0);
            fprintf('Milman-Chu: %d modes + %d static vectors = %d coordinates (%.1f s)\n', ...
                    nModes, obj.nStatic, obj.nReduced, obj.offlineTime);
            if obj.nStatic < nb
                fprintf('  %d static vectors were dependent and dropped\n', nb - obj.nStatic);
            end
        end
    end
end
