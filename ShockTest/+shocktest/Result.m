classdef Result
    %RESULT Response of the contact nodes from one simulation.
    %
    %   res.walls.(name).nodes    node IDs
    %   res.walls.(name).X        [nNodes x nDim] undeformed coordinates
    %   res.walls.(name).U        [nNodes x nDim x nt] displacement
    %   res.walls.(name).normal   [nNodes x nt] displacement along the wall normal
    %   res.walls.(name).gap      [nNodes x 1]
    %   res.walls.(name).force    [nNodes x nt] contact force on the output grid
    %   res.walls.(name).pen      [nNodes x nt] force/k, the penetration the springs see
    %   res.force                 contact force at its own sampling (.t, .F, .k, .rows)

    properties
        label
        t
        walls
        force
        cpuTime         % [s] integration
        offlineTime = 0 % [s] reduced basis (0 for the full model)
    end

    methods
        function obj = Result(label, t, u, model, contact, force, cpuTime)
            % u: free-DOF displacements on the output grid [nFree x nt]
            obj.label   = label;
            obj.t       = t;
            obj.cpuTime = cpuTime;

            [ok, idx] = ismembertol(t, force.t, 1e-6, 'DataScale', max(abs(force.t(end)), eps));
            if ~all(ok)
                error('Result:Grid', 'The force sampling must divide the output spacing.');
            end

            nt = numel(t);
            for i = 1:numel(contact.labels)
                name = contact.labels{i};
                ids  = contact.nodes{i};
                rows = contact.rows{i};
                n    = contact.walls(i).normal(:) / norm(contact.walls(i).normal);

                U  = model.nodalValues(u, ids);
                Un = zeros(numel(ids), nt);
                for d = 1:model.nDim
                    Un = Un + n(d) * reshape(U(:, d, :), numel(ids), nt);
                end
                Fi = full(force.F(rows, idx));

                obj.walls.(name) = struct('nodes', ids, 'X', model.nodes(ids, :), 'U', U, 'normal', Un, ...
                    'gap', contact.gaps(rows), 'force', Fi, ...
                    'pen', Fi ./ contact.stiffness(rows));
            end

            obj.force      = force;
            obj.force.k    = contact.stiffness;
            obj.force.rows = contact.rows;
        end

        function save(obj, file)
            % SAVE Write the result to a .mat file; the folder is created if missing.
            folder = fileparts(file);
            if ~isempty(folder) && ~isfolder(folder), mkdir(folder); end
            res = obj; %#ok<NASGU>
            save(file, 'res', '-v7.3');
        end

        function plotWall(obj, name)
            % PLOTWALL Normal displacement of every node of a wall, with the gap.
            w = obj.walls.(name);
            figure('Color', 'w');
            plot(obj.t*1e6, w.normal', 'Color', [0 0.45 0.74 0.3]);  hold on;
            yline(max(w.gap), 'k--', 'wall');
            xlabel('t [\mus]');  ylabel('u_n');  title(sprintf('%s - %s', obj.label, name));
            grid on;
        end
    end

    methods (Static)
        function obj = load(file)
            % LOAD Read a result written by save.
            s = load(file, 'res');
            obj = s.res;
        end
    end
end
