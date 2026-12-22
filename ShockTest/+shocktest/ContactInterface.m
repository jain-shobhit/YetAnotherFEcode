classdef ContactInterface
    %CONTACTINTERFACE A rigid, frictionless wall facing one node set.
    %
    %   w = shocktest.ContactInterface(set, normal, 'Gap', g)
    %   w = shocktest.ContactInterface(set, normal, 'WallPoint', p0)
    %   w = shocktest.ContactInterface(..., 'Dofs', 'all')
    %
    %   set        name of the node set of the contacting surface
    %   normal     direction from the body towards the wall
    %   Gap        distance node -> wall along the normal, > 0; scalar or per node
    %   WallPoint  a point of the wall plane, for a wall not parallel to the
    %              surface (the gap is then computed node by node)
    %   Dofs       'normal' (default): one interface DOF per node, requires the
    %              normal to be aligned with an axis; 'all': every DOF of the node

    properties
        set
        normal
        gap       = []
        wallPoint = []
        dofs      = 'normal'
    end

    methods
        function obj = ContactInterface(set, normal, varargin)
            p = inputParser;
            addParameter(p, 'Gap', []);
            addParameter(p, 'WallPoint', []);
            addParameter(p, 'Dofs', 'normal', @(s) any(strcmpi(s, {'normal', 'all'})));
            parse(p, varargin{:});

            if isempty(p.Results.Gap) == isempty(p.Results.WallPoint)
                error('ContactInterface:Gap', 'Give exactly one of Gap and WallPoint.');
            end
            obj.set       = char(set);
            obj.normal    = normal(:)';
            obj.gap       = p.Results.Gap;
            obj.wallPoint = p.Results.WallPoint;
            obj.dofs      = lower(p.Results.Dofs);
        end

        function g = gaps(obj, x)
            % GAPS Positive gap of each node, x = [nNodes x nDim] coordinates.
            n = obj.normal(:)' / norm(obj.normal);
            if isempty(obj.wallPoint)
                g = obj.gap(:);
                if isscalar(g), g = g * ones(size(x, 1), 1); end
            else
                g = (obj.wallPoint(:)' - x) * n(:);
            end
            if numel(g) ~= size(x, 1)
                error('ContactInterface:GapSize', '''%s'': one gap per node expected.', obj.set);
            end
            if any(g <= 0)
                error('ContactInterface:InsideWall', ...
                    '''%s'': %d nodes start on or beyond the wall (check the normal sign).', ...
                    obj.set, nnz(g <= 0));
            end
        end
    end
end
