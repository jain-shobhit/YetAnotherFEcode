classdef ModalTruncation < shocktest.rom.ReducedModel
    %MODALTRUNCATION Lowest normal modes of the structure, nothing else.
    %
    %   rom = shocktest.rom.ModalTruncation(model, nModes)
    %
    % Basis: nModes normal modes, made mass-orthonormal. The contact enters only
    % through their shapes, so local deformation at the stoppers is missing:
    % the reference against which the other methods are judged.

    properties (SetAccess = private)
        nModes
        frequencies         % [Hz] of the retained modes
    end

    methods
        function obj = ModalTruncation(model, nModes)
            t0 = tic;
            obj.fe = model;
            obj.nModes = nModes;
            [Phi, w2] = shocktest.rom.ReducedModel.normalModes(model.K, model.M, nModes);
            obj.P = shocktest.rom.ReducedModel.massOrthonormalise(Phi, model.M);
            obj.frequencies = sqrt(w2) / (2*pi);
            obj.project();
            obj.offlineTime = toc(t0);
            fprintf('Modal truncation: %d modes up to %.4g Hz (%.1f s)\n', ...
                    nModes, obj.frequencies(end), obj.offlineTime);
        end
    end
end
