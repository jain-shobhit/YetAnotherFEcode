classdef (Abstract) ComponentModeSynthesis < shocktest.rom.ReducedModel
    %COMPONENTMODESYNTHESIS Reduced model whose first nBnd coordinates are the interface.
    %
    % Common part of CraigBampton and Rubin: the contact DOFs form the
    % interface. Besides simulating the model itself, its basis can be read
    % by columns, which is all InterfaceReduction needs:
    %
    %   U = base.interfaceBasis(Xb)   structure shapes whose interface
    %                                 displacements are the columns of Xb
    %   U = base.modalBasis()         the nModes columns that leave the
    %                                 interface at rest

    properties (SetAccess = protected)
        nModes              % retained normal modes
        bndDofs             % interface DOFs, free numbering
        nBnd
        contact             % shocktest.ContactSet the interface comes from
        pencil = []         % .K .M Guyan pencil in interface displacements [nBnd x nBnd]
        setupTime = 0       % [s] offline work done by the constructor
        interfaceTime = 0   % [s] offline work shared by every InterfaceReduction
    end

    methods (Abstract)
        U = interfaceBasis(obj, Xb)
        U = modalBasis(obj)
    end

    methods
        function prepareInterface(obj)
            % PREPAREINTERFACE Pencil and factors for the interface reductions.
            %   Computed on the first call and kept: they do not depend on the
            %   number of CC modes.
            if ~isempty(obj.pencil), return; end
            t0 = tic;
            [Kbb, Mbb] = guyanPencil(obj.fe, obj.bndDofs, obj.blockWidth(size(obj.fe.K, 1)));
            obj.prepareBasis();
            obj.pencil = struct('K', Kbb, 'M', Mbb);
            obj.interfaceTime = obj.setupTime + toc(t0);
        end
    end

    methods (Access = protected)
        function initInterface(obj, model, contact, nModes)
            obj.fe      = model;
            obj.contact = contact;
            obj.nModes  = nModes;
            obj.bndDofs = contact.bndDofs(:);
            obj.nBnd    = numel(obj.bndDofs);
        end

        function prepareBasis(~)
            % PREPAREBASIS Hook: what interfaceBasis needs besides the pencil.
        end
    end

    methods (Static, Access = protected)
        function nJ = blockWidth(n)
            % BLOCKWIDTH Columns of n doubles that fit in 0.5 GB.
            nJ = max(1, floor(0.5 * 2^30 / (8 * n)));
        end
    end
end

% =====================================================================
function [Kbb, Mbb] = guyanPencil(model, b, nJ)
% Interface stiffness and mass condensed with the static (Guyan) modes:
% the exact low-frequency dynamics of the interface, whatever the basis.
% nJ: static modes computed at a time.
    K = model.K;  M = model.M;
    n  = size(K, 1);
    in = setdiff(1:n, b)';
    nb = numel(b);

    Kii = K(in, in);  Kib = K(in, b);
    Mii = M(in, in);  Mib = M(in, b);
    Kbi = Kib';       Mbi = Mib';
    Kii = (Kii + Kii') / 2;
    dK  = decomposition(Kii, 'chol');

    Kbb = full(K(b, b));
    Mbb = full(M(b, b));
    for j0 = 1:nJ:nb
        J = j0 : min(j0 + nJ - 1, nb);
        Psi = -(dK \ full(Kib(:, J)));
        Kbb(:, J) = Kbb(:, J) + Kbi * Psi;
        Mbb(:, J) = Mbb(:, J) + Mbi * Psi - Kbi * (dK \ full(Mib(:, J) + Mii * Psi));
    end
    Kbb = (Kbb + Kbb') / 2;
    Mbb = (Mbb + Mbb') / 2;
end
