classdef Simulation < handle
    %SIMULATION One shock test: structure (full or reduced), walls, load, integrator.
    %
    %   sim = shocktest.Simulation(model, contact, load, solver)
    %   res = sim.run(tEnd, dtOut)
    %   res = sim.run(tEnd, dtOut, 'ForceStep', dtF)
    %
    %   model    shocktest.Model, or a reduced model built on it
    %   contact  shocktest.ContactSet
    %   load     shocktest.ShockLoad
    %   solver   a shocktest.solver.TransientSolver
    %
    % ForceStep samples the contact force more finely than the output (it must
    % be a multiple of the time step and divide dtOut); impulses need it at
    % every step.

    properties
        model
        contact
        load
        solver
        label = ''
    end

    methods
        function obj = Simulation(model, contact, load, solver, varargin)
            obj.model   = model;
            obj.contact = contact;
            obj.load    = load;
            obj.solver  = solver;
            p = inputParser;
            addParameter(p, 'Label', class(model));
            parse(p, varargin{:});
            obj.label = p.Results.Label;
        end

        function res = run(obj, tEnd, dtOut, varargin)
            p = inputParser;
            addParameter(p, 'ForceStep', []);
            parse(p, varargin{:});

            m = obj.model;
            fe = obj.feModel();
            [N, S] = m.projectContact(obj.contact);

            sys = struct('M', m.M, 'K', m.K, 'C', m.C, ...
                'F', m.projectLoad(obj.load.spatial(fe)), 'profile', obj.load.profile(), ...
                'N', N, 'gap', obj.contact.gaps, 'k', obj.contact.stiffness, 'S', S, ...
                'q0', zeros(size(m.K, 1), 1), 'qd0', zeros(size(m.K, 1), 1));

            tOut = 0 : dtOut : tEnd;
            stride = [];
            if ~isempty(p.Results.ForceStep)
                stride = round(p.Results.ForceStep / obj.solver.TimeStep);
            end

            if obj.solver.Verbose, fprintf('--- %s ---\n', obj.label); end
            tic;
            [q, force] = obj.solver.integrate(sys, tOut, stride);
            cpu = toc;

            u = m.recover(q, force, tOut, obj.contact);
            res = shocktest.Result(obj.label, tOut, u, fe, obj.contact, force, cpu);
            res.offlineTime = 0;
            if isprop(m, 'offlineTime'), res.offlineTime = m.offlineTime; end
        end
    end

    methods (Access = private)
        function fe = feModel(obj)
            % FEMODEL The underlying finite element model.
            if isa(obj.model, 'shocktest.Model'), fe = obj.model; else, fe = obj.model.fe; end
        end
    end
end
