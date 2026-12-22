classdef ShockLoad
    %SHOCKLOAD Half-sine base acceleration, applied as inertial load.
    %
    %   s = shocktest.ShockLoad(peak, direction, duration)
    %
    %   peak       peak acceleration, in the units of the model (e.g. 1e5*9.81 m/s^2)
    %   direction  [1 x nDim], normalised internally
    %   duration   half-sine duration
    %
    % The load is separable, F(t) = M*r * a(t), with r the rigid-body vector
    % along the direction: reduced models project the spatial part once.

    properties
        peak
        direction
        duration
    end

    methods
        function obj = ShockLoad(peak, direction, duration)
            obj.peak      = peak;
            obj.direction = direction(:)' / norm(direction);
            obj.duration  = duration;
        end

        function F = spatial(obj, model)
            % SPATIAL Spatial load vector M*r on the free DOFs.
            nD = model.nDim;
            if numel(obj.direction) ~= nD
                error('ShockLoad:Direction', 'The direction needs %d components.', nD);
            end
            nFull = model.mesh.nDOFs;
            r = zeros(nFull, 1);
            for d = 1:nD
                r(d:nD:nFull) = obj.direction(d);
            end
            F = model.M * model.assembly.constrain_vector(r);
        end

        function f = profile(obj)
            % PROFILE Scalar time profile a(t), as a function handle.
            A = obj.peak;  T = obj.duration;
            f = @(t) A * sin(pi*t/T) * (t <= T);
        end
    end
end
