function ev = contact_impacts(cf, gap_merge)
%CONTACT_IMPACTS Impacts per face from the per-step contact force.
%
%   ev = CONTACT_IMPACTS(cf, gap_merge)
%
% An impact on a penalty contact is a burst of micro-contacts a few ns long
% (the stiff spring chatters against the structure). The total force on each
% face is taken step by step and contacts separated by less than gap_merge
% seconds are merged into one impact.
%
% INPUT
%   cf         contact_force saved with the results (attach_contact_force):
%              .t [1 x n_f], .F [n_c x n_f] sparse, .rows {1 x n_face},
%              .labels {1 x n_face}. Meaningful only when sampled at every
%              step (cfg.contact_force_dt = h_int).
%   gap_merge  [s] largest pause inside one impact (default 100 ns)
%
% OUTPUT
%   ev  struct array, one entry per impact:
%       .face      label of the bumpstop
%       .t_start   first and last instant with a nonzero force [s]
%       .t_end
%       .duration  t_end - t_start + dt [s]
%       .impulse   integral of the total face force [N s]
%       .peak      largest total face force [N]
%       .n_bursts  micro-contacts merged into it
%       .max_nodes largest number of nodes in contact at once

    if nargin < 2 || isempty(gap_merge), gap_merge = 100e-9; end
    t  = cf.t(:)';
    dt = t(2) - t(1);
    if dt > 5e-9
        warning('contact_impacts:Coarse', ...
            'Force sampled every %.3g ns: impulses and peaks are not resolved.', dt * 1e9);
    end
    ev = struct('face', {}, 't_start', {}, 't_end', {}, 'duration', {}, ...
                'impulse', {}, 'peak', {}, 'n_bursts', {}, 'max_nodes', {});
    for i = 1:numel(cf.labels)
        Fi  = cf.F(cf.rows{i}, :);
        tot = full(sum(Fi, 1));
        act = tot > 0;
        if ~any(act), continue; end
        on  = find(diff([false act]) == 1);
        off = find(diff([act false]) == -1);
        % merge bursts separated by less than gap_merge
        k = 1;
        while k <= numel(on)
            j = k;
            while j < numel(on) && (t(on(j+1)) - t(off(j))) < gap_merge
                j = j + 1;
            end
            idx = on(k):off(j);
            nodes = full(sum(Fi(:, idx) > 0, 1));
            e = struct('face', cf.labels{i}, 't_start', t(on(k)), 't_end', t(off(j)), ...
                'duration', t(off(j)) - t(on(k)) + dt, 'impulse', dt * sum(tot(idx)), ...
                'peak', max(tot(idx)), 'n_bursts', j - k + 1, 'max_nodes', max(nodes));
            ev(end+1) = e; %#ok<AGROW>
            k = j + 1;
        end
    end
    if ~isempty(ev)
        [~, o] = sort([ev.t_start]); ev = ev(o);
    end
end
