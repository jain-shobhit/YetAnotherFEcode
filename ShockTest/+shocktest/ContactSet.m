classdef ContactSet < handle
    %CONTACTSET Linear contact operator of a set of walls, with penalty stiffness.
    %
    %   c = shocktest.ContactSet(model, walls, 'Stiffness', k)
    %
    % k is the penalty stiffness of each contact node, in the units of the
    % model (N/m, also with a mesh in um and E in MPa): one value for every
    % node, or one per row of N.
    %
    % One row of N per contact node. With u the free-DOF displacements, the
    % penetration is p = N*u - gaps (positive inside the wall); the wall
    % direction lives in the row of N, so the gaps are always positive.

    properties (SetAccess = private)
        walls          % ContactInterface array
        labels         % {1 x nWalls} set names
        N              % [nC x nFree] sparse contact operator
        gaps           % [nC x 1]
        stiffness      % [nC x 1] penalty stiffness
        nodes          % {1 x nWalls} node IDs, in the row order of N
        rows           % {1 x nWalls} rows of N belonging to each wall
        bndDofs        % interface partition (free DOFs), used by the CMS models
    end

    properties (Dependent)
        nConstraints
    end

    methods
        function obj = ContactSet(model, walls, varargin)
            p = inputParser;
            addParameter(p, 'Stiffness', [], @(k) isnumeric(k) && all(k(:) > 0));
            parse(p, varargin{:});

            obj.walls  = walls(:)';
            obj.labels = {obj.walls.set};
            obj.build(model);

            k = p.Results.Stiffness;
            if isempty(k)
                error('ContactSet:NoStiffness', 'Give the penalty stiffness: ''Stiffness'', k.');
            end
            if isscalar(k), k = k * ones(obj.nConstraints, 1); end
            obj.stiffness = k(:);
        end

        function n = get.nConstraints(obj), n = numel(obj.gaps); end
    end

    methods (Access = private)
        function build(obj, model)
            nD = model.nDim;
            nW = numel(obj.walls);
            r = [];  c = [];  v = [];  g = [];  bnd = [];
            obj.nodes = cell(1, nW);  obj.rows = cell(1, nW);
            row = 0;

            for i = 1:nW
                w   = obj.walls(i);
                n   = w.normal(:) / norm(w.normal);
                ids = model.nodeIds(w.set);
                gi  = w.gaps(model.nodes(ids, :));

                if strcmp(w.dofs, 'normal')
                    [~, ax] = max(abs(n));
                    if abs(abs(n(ax)) - 1) >= 1e-10
                        error('ContactSet:Oblique', ...
                            '''%s'': an oblique normal needs Dofs = ''all''.', w.set);
                    end
                    kk = ax;
                else
                    kk = (1:nD)';
                end
                nk = n(kk);

                kept = false(numel(ids), 1);
                for j = 1:numel(ids)
                    fd  = model.freeIndex((ids(j)-1)*nD + kk');
                    fd  = fd(:);
                    use = fd > 0 & nk ~= 0;   % clamped nodes never touch
                    if ~any(use), continue; end
                    kept(j) = true;
                    row = row + 1;
                    r = [r; repmat(row, nnz(use), 1)];  %#ok<AGROW>
                    c = [c; fd(use)];                   %#ok<AGROW>
                    v = [v; nk(use)];                   %#ok<AGROW>
                    bnd = [bnd; fd(fd > 0)];            %#ok<AGROW>
                end

                g = [g; gi(kept)];                      %#ok<AGROW>
                obj.nodes{i}  = ids(kept);
                obj.rows{i}   = (row - nnz(kept) + 1):row;
            end

            if numel(unique(bnd)) ~= numel(bnd)
                error('ContactSet:SharedDof', 'Contact sets must not share nodes.');
            end
            obj.N       = sparse(r, c, v, row, model.nFree);
            obj.gaps    = g;
            obj.bndDofs = bnd;
        end
    end
end
