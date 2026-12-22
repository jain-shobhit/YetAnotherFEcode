%PLOT_RESULTS Transients and contact forces of saved runs.
%
% Set the choices below and run. Two figures:
%   1. in time: displacement of one node (positive towards the stopper) and
%      total force on the stopper
%   2. where the force acts on the stopper: one map per run
% The runs are the files written by res.save; several are overlaid, and they
% must share mesh and stoppers.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));  setup();

% --- What to plot -----------------------------------------------------
files     = {'rubin_3d.mat'};    % in examples/results, or full paths
stopper   = 'stop_D_bot';        % name of the stopper (2D example: 'T' 'B' 'L' 'R')
node      = [];                  % node ID; [] = the one that goes deepest
map       = 'impulse';           % 'impulse' = force summed over time, 'force' = at one instant
when      = [];                  % [us] impulse: [from to], [] = whole run
                                 %      force: one instant, [] = peak of the total force
decades   = 3;                   % color scale: 3 = logarithmic over 3 decades, 0 = linear
toUm      = 1;                   % mesh unit -> um: 1 if in um, 1e6 if in metres
forceUnit = [char(181) 'N'];     % 'N' for a model in SI units

% --- Load -------------------------------------------------------------
um = [char(181) 'm'];  us = [char(181) 's'];
nRuns = numel(files);
runs  = cell(1, nRuns);
for i = 1:nRuns
    file = files{i};
    if ~isfile(file), file = fullfile(here, 'results', file); end
    runs{i} = shocktest.Result.load(file);
    if ~isfield(runs{i}.walls, stopper)
        error('Unknown stopper "%s". This run has: %s', stopper, ...
              strjoin(fieldnames(runs{i}.walls), ', '));
    end
end
colors = [0 0 0; lines(nRuns)];
widths = [1 + 1.4*(nRuns > 1), ones(1, nRuns)];    % first run thicker, visible under the others
w = runs{1}.walls.(stopper);
if isempty(node)
    [~, j] = max(max(w.normal - w.gap, [], 2));
else
    j = find(w.nodes == node);
    if isempty(j), error('Node %d is not on %s.', node, stopper); end
end

% --- 1. Transients ----------------------------------------------------
figure('Color', 'w', 'Name', 'Transients', 'Position', [80 80 900 620]);
tiledlayout(2, 1, 'TileSpacing', 'compact');

ax1 = nexttile;  hold on;  grid on;  box on;
for i = 1:nRuns
    r = runs{i};
    plot(r.t*1e6, r.walls.(stopper).normal(j, :)*toUm, 'Color', colors(i, :), ...
         'LineWidth', widths(i), 'DisplayName', r.label);
end
yline(w.gap(j)*toUm, '--', 'stopper', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
ylabel(sprintf('Displacement [%s]', um));
title(sprintf('%s, node %d', stopper, w.nodes(j)), 'Interpreter', 'none');
yl = ylim;  ylim(yl + [-0.05 0.1]*diff(yl));
lgd = legend('Interpreter', 'none');  lgd.Layout.Tile = 'south';

ax2 = nexttile;  hold on;  grid on;  box on;
for i = 1:nRuns
    [t, F] = stopperForce(runs{i}, stopper);
    plot(t*1e6, full(sum(F, 1)), 'Color', colors(i, :), 'LineWidth', widths(i));
end
ylabel(sprintf('Total force [%s]', forceUnit));
xlabel(sprintf('t [%s]', us));
linkaxes([ax1 ax2], 'x');
xlim(ax1, runs{1}.t([1 end])*1e6);

% --- 2. Force on the stopper ------------------------------------------
value = zeros(numel(w.nodes), nRuns);
names = cell(1, nRuns);
for i = 1:nRuns
    [t, F] = stopperForce(runs{i}, stopper);
    if strcmp(map, 'impulse')
        span = when;
        if isempty(span), span = t([1 end])*1e6; end
        in = t*1e6 >= span(1) & t*1e6 <= span(2);
        value(:, i) = full(sum(F(:, in), 2)) * (t(2) - t(1))*1e6;
        what = sprintf('%.4g - %.4g %s', span, us);
    else
        if isempty(when), [~, k] = max(sum(F, 1)); else, [~, k] = min(abs(t*1e6 - when)); end
        value(:, i) = full(F(:, k));
        what = sprintf('t = %.4g %s', t(k)*1e6, us);
    end
    names{i} = sprintf('%s, %s', runs{i}.label, what);
end
if strcmp(map, 'impulse'), unit = sprintf('Nodal impulse [%s %s]', forceUnit, us);
else,                      unit = sprintf('Nodal force [%s]', forceUnit);
end

% Axes of the contact face: those along which the nodes are spread
X = w.X * toUm;
[~, d] = sort(max(X) - min(X), 'descend');
d = sort(d(1:size(X, 2) - 1));
xyz = 'xyz';

figure('Color', 'w', 'Name', 'Force on the stopper', 'Position', [120 60 900 min(40 + 270*nRuns, 900)]);
tiledlayout(nRuns, 1, 'TileSpacing', 'compact');
top = max(max(value(:)), realmin);               % same scale for every run
low = top * 10^-decades * (decades > 0);         % below this: white
for i = 1:nRuns
    nexttile;  hold on;  box on;
    if numel(d) == 2
        patch('Faces', delaunay(X(:, d)), 'Vertices', X(:, d), 'FaceVertexCData', max(value(:, i), low), ...
              'FaceColor', 'interp', 'EdgeColor', 'none');
        plot(X(:, d(1)), X(:, d(2)), '.', 'Color', [0.5 0.5 0.5], ...
             'MarkerSize', 3 + 9*(size(X, 1) < 200), 'Clipping', 'off');
        axis equal tight;  clim([low top]);
        if decades > 0, set(gca, 'ColorScale', 'log'); end
        ylabel(sprintf('%s [%s]', xyz(d(2)), um));
        c = colorbar;  c.Label.String = unit;
    else
        stem(X(:, d), value(:, i), 'filled', 'Color', colors(i, :));
        ylim([0 1.05*top]);  grid on;
        ylabel(unit);
    end
    xlabel(sprintf('%s [%s]', xyz(d(1)), um));
    title(sprintf('%s, %s', stopper, names{i}), 'Interpreter', 'none');
end
s = linspace(0, 1, 256)';
colormap(gcf, [1 - 0.35*s.^2, (1 - s).^0.8, (1 - s).^1.3]);      % white to red

% =====================================================================
function [t, F] = stopperForce(res, stopper)
% Force of each node of the stopper, at the force sampling of the run.
    rows = res.force.rows{strcmp(fieldnames(res.walls), stopper)};
    t = res.force.t(:)';
    F = res.force.F(rows, :);
end
