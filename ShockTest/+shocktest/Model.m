classdef Model < handle
    %MODEL Linear finite element model of the structure under test, 2D or 3D.
    %
    %   m = shocktest.Model(meshFile, elementType, 'E', E, 'nu', nu, 'rho', rho)
    %   m.addNodeSet('anchor', box)       % box = [nDim x 2] of [min max]
    %   m.clamp('anchor')
    %   m.assemble()
    %   m.setRayleighDamping([Q1 Q2], [f1 f2])
    %
    % Mesh sources: an Abaqus .inp or a .mat holding 'nodes', 'elements' and,
    % optionally, 'nodeSets' (struct: set name -> node IDs). Node sets are read
    % from both. In an .inp, sets named 'ContactInterface_X' are renamed 'X'
    % (bare 'ContactInterface' -> 'C').
    %
    % All matrices are stored on the FREE DOFs (constrained numbering). Units
    % are whatever the mesh and material use; they only need to be consistent.

    properties (SetAccess = private)
        meshFile
        elementType             % TRI3 TRI6 QUAD4 QUAD8 | WED15 HEX8 HEX20 TET4 TET10
        E   = 165e9
        nu  = 0.25
        rho = 2330
        thickness = 10e-6       % out-of-plane thickness, 2D only

        nodes                   % [nNodes x nDim]
        elements                % connectivity
        nDim
        nodeSets = struct()     % name -> node IDs
        clampedNodes = []

        mesh                    % YaFEc Mesh
        assembly                % YaFEc Assembly
        M, K, C                 % mass, stiffness, damping on the free DOFs
        rayleigh = [0 0]        % [alpha beta] of C = alpha*M + beta*K

        frequencies             % [Hz], from computeModes
        modes                   % mode shapes on the free DOFs
    end

    properties (Dependent)
        nDofPerNode
        nFree
    end

    methods
        function obj = Model(meshFile, elementType, varargin)
            p = inputParser;
            addParameter(p, 'E', obj.E);
            addParameter(p, 'nu', obj.nu);
            addParameter(p, 'rho', obj.rho);
            addParameter(p, 'Thickness', obj.thickness);
            parse(p, varargin{:});

            obj.meshFile    = meshFile;
            obj.elementType = upper(elementType);
            obj.E   = p.Results.E;
            obj.nu  = p.Results.nu;
            obj.rho = p.Results.rho;
            obj.thickness = p.Results.Thickness;
            obj.importMesh();
        end

        function n = get.nDofPerNode(obj), n = obj.nDim; end
        function n = get.nFree(obj),       n = size(obj.K, 1); end

        % ------------------------------------------------------------------
        %  Node sets and boundary conditions
        % ------------------------------------------------------------------
        function addNodeSet(obj, name, varargin)
            % ADDNODESET Node set from one or more boxes (their union).
            %   Each box is [nDim x 2] of [min max]; use -inf/inf to leave a
            %   direction free. A set of the same name is replaced.
            keep = false(size(obj.nodes, 1), 1);
            for b = varargin
                box = b{1};
                if ~isequal(size(box), [obj.nDim 2])
                    error('Model:BadBox', 'A box must be %dx2.', obj.nDim);
                end
                in = true(size(keep));
                for d = 1:obj.nDim
                    in = in & obj.nodes(:,d) >= box(d,1) & obj.nodes(:,d) <= box(d,2);
                end
                keep = keep | in;
            end
            if ~any(keep)
                warning('Model:EmptySet', 'Node set ''%s'' matched no node.', name);
            end
            obj.nodeSets.(matlab.lang.makeValidName(name)) = find(keep);
        end

        function ids = nodeIds(obj, name)
            % NODEIDS Node IDs of a set.
            if ~isfield(obj.nodeSets, name)
                error('Model:NoSet', 'Node set ''%s'' does not exist. Available: %s', ...
                    name, strjoin(fieldnames(obj.nodeSets)', ', '));
            end
            ids = obj.nodeSets.(name);
        end

        function clamp(obj, varargin)
            % CLAMP Fix every DOF of the nodes in the given sets.
            ids = [];
            for i = 1:numel(varargin)
                ids = [ids; obj.nodeIds(varargin{i})]; %#ok<AGROW>
            end
            obj.clampedNodes = unique(ids);
        end

        % ------------------------------------------------------------------
        %  Assembly
        % ------------------------------------------------------------------
        function assemble(obj)
            % ASSEMBLE Build the YaFEc mesh and the free-DOF M and K.
            mat = KirchoffMaterial();
            set(mat, 'YOUNGS_MODULUS', obj.E, 'DENSITY', obj.rho, 'POISSONS_RATIO', obj.nu);
            t = obj.thickness;
            switch obj.elementType
                case 'TRI3',  mat.PLANE_STRESS = true; ctor = @() Tri3Element(t, mat);
                case 'TRI6',  mat.PLANE_STRESS = true; ctor = @() Tri6Element(t, mat);
                case 'QUAD4', mat.PLANE_STRESS = true; ctor = @() Quad4Element(t, mat);
                case 'QUAD8', mat.PLANE_STRESS = true; ctor = @() Quad8Element(t, mat);
                case 'WED15', ctor = @() Wed15Element(mat);
                case 'HEX8',  ctor = @() Hex8Element(mat);
                case 'HEX20', ctor = @() Hex20Element(mat);
                case 'TET4',  ctor = @() Tet4Element(mat);
                case 'TET10', ctor = @() Tet10Element(mat);
                otherwise
                    error('Model:BadElement', 'Unsupported element type ''%s''.', obj.elementType);
            end

            obj.mesh = Mesh(obj.nodes);
            obj.mesh.create_elements_table(obj.elements, ctor);
            if isempty(obj.clampedNodes)
                warning('Model:NoBC', 'No node is clamped: K is singular.');
            else
                obj.mesh.set_essential_boundary_condition(obj.clampedNodes, 1:obj.nDim, 0);
            end

            obj.assembly = Assembly(obj.mesh);
            Mf = obj.assembly.mass_matrix();
            [Kf, ~] = obj.assembly.tangent_stiffness_and_force(zeros(obj.mesh.nDOFs, 1));

            % A connectivity with negative Jacobians flips the sign of both
            % M and K; the modes do not notice, everything else does.
            d = diag(Mf);  d = d(d ~= 0);
            if all(d < 0)
                Mf = -Mf;  Kf = -Kf;
            elseif any(d < 0)
                error('Model:MixedOrientation', ...
                    'Element orientation is inconsistent across the mesh.');
            end

            obj.M = obj.assembly.constrain_matrix(Mf);
            obj.K = obj.assembly.constrain_matrix(Kf);
            obj.C = sparse(size(obj.K, 1), size(obj.K, 2));
        end

        function computeModes(obj, n)
            % COMPUTEMODES Lowest n normal modes of the clamped structure.
            [V, om] = eigs(obj.K, obj.M, n, 'SM');
            [obj.frequencies, ind] = sort(sqrt(diag(om)) / (2*pi));
            obj.modes = V(:, ind);
        end

        function setRayleighDamping(obj, Q, f)
            % SETRAYLEIGHDAMPING C = alpha*M + beta*K with quality factor Q(i) at f(i).
            %   Q  [Q1 Q2] quality factors
            %   f  [f1 f2] frequencies [Hz] at which they hold, distinct
            isPair = @(x) isnumeric(x) && isreal(x) && numel(x) == 2 && ...
                          all(isfinite(x(:))) && all(x(:) > 0);
            if nargin ~= 3 || ~isPair(Q) || ~isPair(f) || f(1) == f(2)
                error('Model:Damping', ['Use setRayleighDamping([Q1 Q2], [f1 f2]): two ' ...
                      'positive quality factors and two distinct frequencies in Hz.']);
            end
            w1 = 2*pi*f(1);        w2 = 2*pi*f(2);
            z1 = 1/(2*Q(1));       z2 = 1/(2*Q(2));
            a = (2*w1*w2*(z1*w2 - z2*w1)) / (w2^2 - w1^2);
            b = (2*(z2*w2 - z1*w1)) / (w2^2 - w1^2);
            if a < 0 || b < 0
                warning('Model:NegativeRayleigh', 'Negative Rayleigh coefficient: damping is not passive.');
            end
            obj.rayleigh = [a b];
            obj.C = a*obj.M + b*obj.K;
        end

        % ------------------------------------------------------------------
        %  DOF bookkeeping
        % ------------------------------------------------------------------
        function idx = freeIndex(obj, fullDofs)
            % FREEINDEX Free-DOF index of full-numbering DOFs (0 if clamped).
            idx = obj.assembly.free2constrained_index(fullDofs);
        end

        function U = nodalValues(obj, q, ids)
            % NODALVALUES Displacements of given nodes from free-DOF vectors.
            %   q [nFree x nt] -> U [nNodes x nDim x nt], clamped DOFs = 0.
            nD = obj.nDim;  nt = size(q, 2);
            U = zeros(numel(ids), nD, nt);
            for d = 1:nD
                f = obj.freeIndex((ids(:)-1)*nD + d);
                f = f(:);
                Ud = zeros(numel(ids), nt);
                Ud(f > 0, :) = q(f(f > 0), :);
                U(:, d, :) = reshape(Ud, numel(ids), 1, nt);
            end
        end

        % ------------------------------------------------------------------
        %  Interface used by Simulation (shared with the reduced models)
        % ------------------------------------------------------------------
        function F = projectLoad(~, F)
            % PROJECTLOAD Load in the solved coordinates (identity for the FOM).
        end

        function [N, S] = projectContact(~, contact)
            % PROJECTCONTACT Contact operator and compliance in solved coordinates.
            N = contact.N;  S = [];
        end

        function u = toPhysical(~, q)
            % TOPHYSICAL Free-DOF displacements from solved coordinates.
            u = q;
        end

        function u = recover(~, q, ~, ~, ~)
            % RECOVER Displacements saved in the Result: recover(q, force, t, contact).
            u = q;
        end

        % ------------------------------------------------------------------
        %  Plots
        % ------------------------------------------------------------------
        function plotNodeSets(obj)
            % PLOTNODESETS Mesh with every node set marked.
            figure('Color', 'w');
            PlotMesh(obj.nodes, obj.plotConnectivity(), 0);  hold on;
            names = fieldnames(obj.nodeSets);
            for i = 1:numel(names)
                x = obj.nodes(obj.nodeSets.(names{i}), :);
                if obj.nDim == 3
                    plot3(x(:,1), x(:,2), x(:,3), 'o', 'DisplayName', names{i});
                else
                    plot(x(:,1), x(:,2), 'o', 'DisplayName', names{i});
                end
            end
            legend('Location', 'bestoutside', 'Interpreter', 'none');  axis equal;
            if obj.nDim == 3, view(3); end
        end

        function plotMode(obj, k, scale)
            % PLOTMODE Mode k on the mesh; default scale = 20% of model size.
            if nargin < 3
                scale = 0.2 * max(max(obj.nodes) - min(obj.nodes));
            end
            v = reshape(obj.assembly.unconstrain_vector(obj.modes(:, k)), obj.nDim, []).';
            v = v / max(sqrt(sum(v.^2, 2)));
            figure('Color', 'w');
            PlotMesh(obj.nodes, obj.plotConnectivity(), 0);  hold on;
            PlotFieldonDeformedMesh(obj.nodes, obj.plotConnectivity(), v, 'factor', scale);
            title(sprintf('Mode %d - %.4g Hz', k, obj.frequencies(k)));  axis equal;
            if obj.nDim == 3, view(3); end
        end
    end

    methods (Access = private)
        function importMesh(obj)
            [~, ~, ext] = fileparts(obj.meshFile);
            switch lower(ext)
                case '.inp', obj.importInp();
                case '.mat', obj.importMat();
                otherwise, error('Model:BadFile', 'Mesh must be .inp or .mat.');
            end
            obj.nDim = size(obj.nodes, 2);
        end

        function importMat(obj)
            S = load(obj.meshFile);
            obj.nodes    = double(S.nodes);
            obj.elements = double(S.elements);
            if ~isfield(S, 'nodeSets'), return; end
            for name = fieldnames(S.nodeSets)'
                ids = double(S.nodeSets.(name{1}));
                if any(ids < 1 | ids > size(obj.nodes, 1))
                    error('Model:SetMismatch', 'Node set ''%s'' does not belong to this mesh.', name{1});
                end
                obj.storeSet(name{1}, ids);
            end
        end

        function importInp(obj)
            info = abqmesh(obj.meshFile);
            obj.nodes    = info.nodes;
            obj.elements = info.elem{1};

            % Node sets are parsed here: abqmesh misses part-level sets and
            % the compact 'generate' form.
            txt = splitlines(fileread(obj.meshFile));
            name = '';  gen = false;
            for i = 1:numel(txt)
                line = strtrim(txt{i});
                if isempty(line) || startsWith(line, '**'), continue; end
                if startsWith(line, '*Nset', 'IgnoreCase', true)
                    tok  = regexpi(line, 'nset\s*=\s*([^,]+)', 'tokens', 'once');
                    name = interfaceName(strtrim(tok{1}));
                    gen  = ~isempty(regexpi(line, ',\s*generate\s*(,|$)', 'once'));
                elseif startsWith(line, '*')
                    name = '';
                elseif ~isempty(name)
                    v = sscanf(line, '%f,');
                    if gen
                        v = cell2mat(arrayfun(@(j) v(j):max(v(j+2),1):v(j+1), ...
                            1:3:numel(v), 'UniformOutput', false))';
                    end
                    obj.storeSet(name, v);
                end
            end
        end

        function storeSet(obj, name, ids)
            name = matlab.lang.makeValidName(name);
            if isfield(obj.nodeSets, name)
                ids = [obj.nodeSets.(name); ids(:)];
            end
            obj.nodeSets.(name) = unique(ids(:));
        end

        function conn = plotConnectivity(obj)
            switch obj.elementType
                case 'TRI6',  conn = obj.elements(:, [1 4 2 5 3 6]);
                case 'QUAD8', conn = obj.elements(:, [1 5 2 6 3 7 4 8]);
                otherwise,    conn = obj.elements;
            end
        end
    end
end

function name = interfaceName(name)
% 'ContactInterface_X' -> 'X', bare 'ContactInterface' -> 'C'.
    prefix = 'ContactInterface';
    if strncmpi(name, prefix, numel(prefix))
        name = regexprep(name(numel(prefix)+1:end), '^[_\-]', '');
        if isempty(name), name = 'C'; end
    end
end
