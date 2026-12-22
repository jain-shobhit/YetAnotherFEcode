classdef (Abstract) TransientSolver < handle
    %TRANSIENTSOLVER Interface of the time integrators.
    %
    %   [q, force] = solver.integrate(sys, tOut, forceStride)
    %
    %   sys          struct with fields
    %                  M, K, C   system matrices in the solved coordinates
    %                  F         spatial load vector, load(t) = F*profile(t)
    %                  profile   @(t) scalar time profile
    %                  N, gap, k, S   contact operator, gaps, stiffness, compliance
    %                  q0, qd0   initial state
    %   tOut         output instants, starting at 0
    %   forceStride  integration steps between contact-force samples
    %                ([] = one sample per output instant)
    %
    %   q            [n x numel(tOut)] solution on the output grid
    %   force        .t sample instants, .F [nC x nt] sparse force per constraint
    %
    % Progress: with Verbose = true a line is printed every ProgressStep
    % (fraction of the simulated time), then a summary at the end.

    properties
        Verbose      = true
        ProgressStep = 0.1
    end

    properties (Access = private)
        clock_          % tic of the current run
        tEnd_
        next_           % simulated time of the next progress line
    end

    methods (Abstract)
        [q, force] = integrate(obj, sys, tOut, forceStride)
    end

    methods (Access = protected)
        function progressStart(obj, tEnd, header)
            % PROGRESSSTART Start the clock and print the run header.
            obj.clock_ = tic;
            obj.tEnd_  = tEnd;
            obj.next_  = obj.ProgressStep * tEnd;
            if obj.Verbose, fprintf('%s\n', header); end
        end

        function tf = progressDue(obj, t)
            % PROGRESSDUE True when t has passed the next checkpoint (the end
            % is left to progressEnd).
            tf = obj.Verbose && t >= obj.next_ * (1 - 1e-12) && t < obj.tEnd_ * (1 - 1e-12);
        end

        function progress(obj, t, info)
            % PROGRESS Print one progress line; call it when progressDue is true.
            %   info: text appended to the line (e.g. Newton iterations).
            el  = toc(obj.clock_);
            frc = t / obj.tEnd_;
            fprintf('  %3.0f %% | t = %.4g s | %s elapsed, ~%s left | %s\n', 100*frc, t, ...
                    shocktest.solver.TransientSolver.wallTime(el), ...
                    shocktest.solver.TransientSolver.wallTime(el*(1 - frc)/frc), info);
            obj.next_ = (floor(frc / obj.ProgressStep + 1e-9) + 1) * obj.ProgressStep * obj.tEnd_;
        end

        function progressEnd(obj, info)
            % PROGRESSEND Print the total wall time.
            if obj.Verbose
                fprintf('  done in %s | %s\n', ...
                        shocktest.solver.TransientSolver.wallTime(toc(obj.clock_)), info);
            end
        end

        function parseCommon(obj, p)
            % PARSECOMMON Copy the options shared by every solver from a parsed inputParser.
            obj.Verbose      = p.Results.Verbose;
            obj.ProgressStep = p.Results.ProgressStep;
        end
    end

    methods (Static, Access = protected)
        function addCommon(p)
            % ADDCOMMON Declare the options shared by every solver.
            addParameter(p, 'Verbose', true, @(x) islogical(x) || isnumeric(x));
            addParameter(p, 'ProgressStep', 0.1, @(x) x > 0 && x <= 1);
        end

        function s = wallTime(sec)
            % WALLTIME Wall time as '42 s', '3 min 05 s' or '1 h 02 min'.
            sec = round(sec);
            if sec < 60
                s = sprintf('%d s', sec);
            elseif sec < 3600
                s = sprintf('%d min %02d s', floor(sec/60), mod(sec, 60));
            else
                s = sprintf('%d h %02d min', floor(sec/3600), floor(mod(sec, 3600)/60));
            end
        end
    end
end
