classdef (Abstract) ReducedModel < handle
    %REDUCEDMODEL Galerkin reduction u = P*q of a shocktest.Model.
    %
    % Subclasses build the basis P on the free DOFs and call project(). The
    % reduced model then plugs into shocktest.Simulation like the full one:
    % gaps and penalty stay physical, the contact operator becomes N*P.
    %
    % The damping is projected when the basis is built: call
    % model.setRayleighDamping before constructing the reduced model.

    properties (SetAccess = protected)
        fe                  % shocktest.Model the basis is built on
        P                   % basis on the free DOFs [nFree x r]
        M, K, C             % reduced matrices [r x r]
        nReduced            % r
        offlineTime = 0     % [s] basis and projection
    end

    properties (Access = protected)
        built = true        % false: P, M, K, C are computed by build() when first read
    end

    methods
        function P = get.P(obj), obj.ensureBuilt(); P = obj.P; end
        function M = get.M(obj), obj.ensureBuilt(); M = obj.M; end
        function K = get.K(obj), obj.ensureBuilt(); K = obj.K; end
        function C = get.C(obj), obj.ensureBuilt(); C = obj.C; end

        function disp(obj)
            % DISP One line; the default display would read P and trigger build().
            fprintf('  %s with %d coordinates\n', class(obj), obj.nReduced);
        end

        % --- Interface used by Simulation (same as shocktest.Model) -------
        function F = projectLoad(obj, F)
            % PROJECTLOAD Load in the reduced coordinates.
            F = obj.P' * F;
        end

        function [N, S] = projectContact(obj, contact)
            % PROJECTCONTACT Contact operator in the reduced coordinates, no compliance.
            N = contact.N * obj.P;  S = [];
        end

        function u = toPhysical(obj, q)
            % TOPHYSICAL Free-DOF displacements from reduced coordinates.
            u = obj.P * q;
        end

        function u = recover(obj, q, ~, ~, ~)
            % RECOVER Displacements saved in the Result: recover(q, force, t, contact).
            u = obj.toPhysical(q);
        end
    end

    methods (Access = private)
        function ensureBuilt(obj)
            if obj.built, return; end
            obj.built = true;               % before build(), which reads P itself
            try
                obj.build();
            catch err
                obj.built = false;
                rethrow(err);
            end
        end
    end

    methods (Access = protected)
        function build(~)
            % BUILD Hook for classes that delay their basis (built = false).
        end

        function project(obj)
            % PROJECT Reduced matrices, symmetrised against round-off.
            P = obj.P;
            obj.M = P' * obj.fe.M * P;
            obj.K = P' * obj.fe.K * P;
            obj.C = P' * obj.fe.C * P;
            obj.M = (obj.M + obj.M') / 2;
            obj.K = (obj.K + obj.K') / 2;
            obj.C = (obj.C + obj.C') / 2;
            obj.nReduced = size(P, 2);
        end
    end

    methods (Static, Access = protected)
        function [Phi, w2] = normalModes(K, M, n)
            % NORMALMODES Lowest n modes of (K, M), ascending, unit modal mass.
            [Phi, D] = eigs(K, M, n, 'smallestabs');
            [~, idx] = sort(diag(D));
            Phi = Phi(:, idx);
            w2  = diag(D(idx, idx));
            for i = 1:size(Phi, 2)
                Phi(:, i) = Phi(:, i) / sqrt(Phi(:, i)' * M * Phi(:, i));
            end
        end

        function Q = massOrthonormalise(V, M)
            % MASSORTHONORMALISE Columns of V made M-orthonormal, in order.
            %   Gram-Schmidt with one re-orthogonalisation pass, so one product
            %   with M per vector. A vector whose M-norm falls below 1e-10 of
            %   its original one is dependent on the previous ones and dropped.
            %   Also needed for eigs modes: near-repeated frequencies leave
            %   them M-orthogonal only to about 1e-4.
            [n, k] = size(V);
            Q  = zeros(n, k);
            MQ = zeros(n, k);
            j = 0;
            for i = 1:k
                v  = V(:, i);
                n0 = sqrt(v' * (M * v));
                for pass = 1:2
                    v = v - Q(:, 1:j) * (MQ(:, 1:j)' * v);
                end
                Mv = M * v;
                nv = sqrt(v' * Mv);
                if nv > 1e-10 * n0
                    j = j + 1;
                    Q(:, j)  = v / nv;
                    MQ(:, j) = Mv / nv;
                end
            end
            Q = Q(:, 1:j);
        end
    end
end
