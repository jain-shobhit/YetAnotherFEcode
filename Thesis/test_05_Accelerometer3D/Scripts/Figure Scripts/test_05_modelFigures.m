%% =====================================================================
%  MODEL FIGURES - 3D accelerometer, coarse mesh (Accel3D_V1.mat)
%
%    nodesets_3D   two views of the mesh, one above the other: (a) from above,
%                  with the four stoppers of the upper face of the proof mass
%                  (z = 30.3 um) and the upper anchors; (b) from below, with
%                  the four stoppers of the lower face (z = 0) and the lower
%                  anchors. A tab (A-D) has the same colour on both faces.
%    modes_3D      first four vibration modes on the deformed mesh (largest
%                  displacement scaled to def_max), colour = displacement
%                  magnitude normalised to its maximum
%
%  Same model as test_05_main: um / MPa / kg, E = 168 GPa, nu = 0.23,
%  rho = 2330 kg/m^3, WED15. The node sets are the geometric boxes of
%  test_05_main. Style of the 2D figures: LaTeX labels, 8 pt at final size,
%  vector PDF.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
addpath(fullfile(test_root, 'mesh'));
if isempty(which('KirchoffMaterial'))
    run(fullfile(test_root, '..', '..', 'startup.m'));
end
cd(test_root);

%% --- Configuration ----------------------------------------------------
n_modes = 4;
def_max = 40;                       % largest displacement of the deformed shapes [um]
out_dir = fullfile(test_root, 'figures');
fs = 8;
panel = 'abcd';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

col_fill = [0.94 0.96 0.99];
col_edge = [0.50 0.54 0.62];
tabs = {'A', [0.835 0.369 0.000], 'o'; 'B', [0.902 0.624 0.000], 'd'; ...
        'C', [0.580 0.240 0.690], '^'; 'D', [0.000 0.560 0.500], 'v'};
col_anchor = [0 0 0];
z_top = 30.3; z_bot = 0.0; z_anc = [52.3, -2.18]; tol = 1e-3;
tab = { 'A', [-202.875 -172.875], [-115.000 -105.000]
        'B', [ 172.875  202.875], [-115.000 -105.000]
        'C', [-151.350 -121.350], [ 139.825  149.825]
        'D', [ 162.875  192.875], [ 139.825  149.825] };

%% --- Model (as in test_05_main) ---------------------------------------
box = @(x, y, z) [x(1)-tol x(2)+tol; y(1)-tol y(2)+tol; z-tol z+tol];
specs = struct();
for it = 1:size(tab, 1)
    specs.(['stop_' tab{it,1} '_top']) = struct('box', box(tab{it,2}, tab{it,3}, z_top));
    specs.(['stop_' tab{it,1} '_bot']) = struct('box', box(tab{it,2}, tab{it,3}, z_bot));
end
specs.anchor = [struct('box', [-inf inf; -inf inf; z_anc(1)-tol z_anc(1)+tol]), ...
                struct('box', [-inf inf; -inf inf; z_anc(2)-tol z_anc(2)+tol])];

S = FeStructure();
S.mesh_file    = 'Accel3D_V1.mat';
S.element_type = 'WED15';
S.E = 168e3; S.nu = 0.23; S.rho = 2.33e-15;
S.set_specs = specs;
S.bc_sets   = {'anchor'};
S.build();
X = S.nodes;                                        % [um]
[skin, ~] = getSkin3D(S.elements);
skin = skin.';
fprintf('%d nodes, %d elements, %d skin faces\n', size(X, 1), size(S.elements, 1), size(skin, 1));

%% --- Figure 1: node sets, above and below -----------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 7.5]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
face  = {'top', 'bot'};
zlev  = [z_anc(1), z_anc(2)];
elev  = [32, -32];
title_str = {'from above, upper face', 'from below, lower face'};
for p = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    patch(ax, 'Faces', skin, 'Vertices', X, 'FaceColor', 'w', 'EdgeColor', col_edge, 'LineWidth', 0.1, ...
        'FaceLighting', 'none');
    off = sign(elev(p)) * 0.8;                       % lift the markers off the surface
    h = gobjects(1, 5); lab = cell(1, 5);
    for k = 1:size(tabs, 1)
        n = S.node_sets.(['stop_' tabs{k, 1} '_' face{p}]);
        if p == 1, fcol = tabs{k, 2}; else, fcol = 'w'; end     % upper: filled, lower: open
        h(k) = plot3(ax, X(n, 1), X(n, 2), X(n, 3) + off, tabs{k, 3}, 'Color', tabs{k, 2}, ...
            'MarkerFaceColor', fcol, 'MarkerSize', 3.4, 'LineWidth', 0.9, 'LineStyle', 'none');
        lab{k} = sprintf('%s %s (%d)', tabs{k, 1}, face{p}, numel(n));
    end
    a = S.node_sets.anchor; a = a(abs(X(a, 3) - zlev(p)) < 0.01);
    h(5) = plot3(ax, X(a, 1), X(a, 2), X(a, 3) + off, 's', 'Color', col_anchor, ...
        'MarkerFaceColor', col_anchor, 'MarkerSize', 3.2, 'LineStyle', 'none');
    lab{5} = 'anchors';
    axis(ax, 'equal'); axis(ax, 'off'); view(ax, -32, elev(p));
    xlim(ax, [min(X(:, 1)) max(X(:, 1))]); ylim(ax, [min(X(:, 2)) max(X(:, 2))]); zlim(ax, [min(X(:, 3)) - 2, max(X(:, 3)) + 2]);   % room for the lifted markers
    title(ax, sprintf('(%s) %s, %d anchored nodes', panel(p), title_str{p}, numel(a)), 'Interpreter', 'latex', ...
        'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    camproj(ax, 'perspective'); camva(ax, 6);        % narrow field of view: mild perspective
    hh{p} = h; ll{p} = lab;
    fprintf('(%s) %s: anchors %d\n', panel(p), face{p}, numel(a));
end
% eight stoppers (A-D on the upper face and on the lower one) and the anchors,
% ordered so that the two faces of a tab sit in the same column
order = reshape([1:4; 1:4], 1, []);
hl = [reshape([hh{1}(1:4); hh{2}(1:4)], 1, []), hh{1}(5)];
ll_all = [reshape([ll{1}(1:4); ll{2}(1:4)], 1, []), {'anchors'}];
lg = legend(ax, hl, ll_all, 'Interpreter', 'latex', 'FontSize', fs - 0.5, 'NumColumns', 5, 'Box', 'off');
lg.Layout.Tile = 'south';
export_fig2(fig, fullfile(out_dir, 'nodesets_3D_persp'), true);

%% --- Figure 2: first four modes ---------------------------------------
S.compute_eigenmodes(n_modes);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 14 8.6]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'tight', 'Padding', 'compact');
Xd = cell(1, n_modes); mag = cell(1, n_modes);
% rigid motion of the proof mass in each mode: least-squares fit u = t + w x (x - c) on the
% 8 stopper tabs (4 upper, 4 lower), drawn as one symbol: a straight arrow for a translation,
% a curved one (right-hand rule) around the rotation axis for a rotation
mass_nodes = [];
for k = 1:size(tabs, 1)
    mass_nodes = [mass_nodes; S.node_sets.(['stop_' tabs{k, 1} '_top']); S.node_sets.(['stop_' tabs{k, 1} '_bot'])]; %#ok<AGROW>
end
c0 = mean(X(mass_nodes, :), 1); r_arc = 110; z_sym = z_top + 25;
sym = struct('kind', cell(1, n_modes), 'P', [], 'tip', [], 'ax', []);
for m = 1:n_modes
    v = reshape(S.mode_shapes(:, m), S.MeshObj.nDOFPerNode, []).';
    mag{m} = sqrt(sum(v .^ 2, 2));                  % max = 1 (nodal normalisation)
    Xd{m}  = X + def_max * v / max(mag{m});
    U = (Xd{m}(mass_nodes, :) - X(mass_nodes, :));
    Rr = X(mass_nodes, :) - c0; n = size(Rr, 1);
    A = zeros(3 * n, 6); b = zeros(3 * n, 1);
    for i = 1:n
        A(3*i-2:3*i, :) = [eye(3), -skew(Rr(i, :))]; b(3*i-2:3*i) = U(i, :).';
    end
    q = A \ b; t = q(1:3).'; w = q(4:6).';
    Rm = sqrt(mean(sum(Rr .^ 2, 2)));
    res = norm(b - A * q) / norm(b);
    fprintf('mode %d: |t| = %.1f um, |w| Rm = %.1f um, residual %.0f %%, w = %s\n', m, norm(t), norm(w) * Rm, 100 * res, mat2str(w / norm(w), 2));
    if norm(w) * Rm > norm(t)                       % rotation: arc about w, above the body
        ax_w = w / norm(w); up = [0 0 1];
        if abs(ax_w(3)) > 0.9                       % axis along z: flat circle above the anchor block
            c_draw = [c0(1:2), 85]; e_u = [1 0 0]; e_v = cross(ax_w, e_u); phi = linspace(0, 300 * pi / 180, 70).';
        else                                        % horizontal axis: arc over the top, 160 deg
            c_draw = [c0(1:2), z_top + 10]; e_u = up - (up * ax_w.') * ax_w; e_u = e_u / norm(e_u);
            e_v = cross(ax_w, e_u); phi = linspace(-80, 80, 60).' * pi / 180;
        end
        sym(m).kind = 'rot'; sym(m).P = c_draw + r_arc * (cos(phi) * e_u + sin(phi) * e_v); sym(m).ax = ax_w;
        sym(m).tip = sym(m).P(end, :) - sym(m).P(end - 2, :);
    else                                            % translation: straight arrow above the body
        c_draw = [c0(1:2), 85]; sym(m).ax = [0 0 1];
        sym(m).kind = 'trans'; sym(m).P = [c_draw - r_arc * t / norm(t); c_draw + r_arc * t / norm(t)];
        sym(m).tip = sym(m).P(2, :) - sym(m).P(1, :);
    end
end
allx = cell2mat(Xd(:));                             % limits from the structure only: the symbols may stick out
lim = [min(allx); max(allx)]; pad = 0.005 * max(lim(2, :) - lim(1, :));
axs = gobjects(1, n_modes);
for m = 1:n_modes
    ax = nexttile(tl); hold(ax, 'on'); axs(m) = ax;
    patch(ax, 'Faces', skin, 'Vertices', Xd{m}, 'FaceVertexCData', mag{m}, 'FaceColor', 'interp', ...
        'EdgeColor', [0.1 0.1 0.1], 'EdgeAlpha', 0.15, 'LineWidth', 0.1);
    P = sym(m).P; dtip = sym(m).tip / norm(sym(m).tip);
    if strcmp(sym(m).kind, 'rot')
        plot3(ax, P(:, 1), P(:, 2), P(:, 3), '-', 'Color', [0.05 0.05 0.05], 'LineWidth', 1.8, 'Clipping', 'off');
        hd = 22; nrm = cross(sym(m).ax, dtip);      % arrow head: a V at the end of the arc
        Hv = [P(end, :) - hd * dtip + 0.45 * hd * nrm; P(end, :); P(end, :) - hd * dtip - 0.45 * hd * nrm];
        plot3(ax, Hv(:, 1), Hv(:, 2), Hv(:, 3), '-', 'Color', [0.05 0.05 0.05], 'LineWidth', 1.8, 'Clipping', 'off');
    else
        quiver3(ax, P(1, 1), P(1, 2), P(1, 3), P(2, 1) - P(1, 1), P(2, 2) - P(1, 2), P(2, 3) - P(1, 3), 0, ...
            'Color', [0.05 0.05 0.05], 'LineWidth', 1.8, 'MaxHeadSize', 0.5, 'Clipping', 'off');
    end
    axis(ax, 'equal'); axis(ax, 'off'); view(ax, -32, 32);
    xlim(ax, [lim(1, 1) - pad, lim(2, 1) + pad]); ylim(ax, [lim(1, 2) - pad, lim(2, 2) + pad]);
    zlim(ax, [lim(1, 3) - pad, lim(2, 3) + pad]);
    clim(ax, [0 1]); colormap(ax, parula(256));
    title(ax, sprintf('(%s) Mode %d: %.4g kHz', panel(m), m, S.frequencies(m) / 1e3), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
end
cb = colorbar(ax); cb.Layout.Tile = 'east';
cb.Label.Interpreter = 'latex'; cb.Label.String = '$|\mathbf{\Phi}|$'; cb.Label.FontSize = fs;
cb.TickLabelInterpreter = 'latex'; cb.FontSize = fs; cb.LineWidth = 0.6;
% reference frame: a small triad, same view, at the lower left of each panel
drawnow;
for m = 1:n_modes
    ip = axs(m).InnerPosition;
    at = axes(fig, 'Position', [ip(1), ip(2), 0.11, 0.15]); hold(at, 'on');
    quiver3(at, 0, 0, 0, 1, 0, 0, 0, 'Color', 'k', 'LineWidth', 1.0, 'MaxHeadSize', 0.7);
    quiver3(at, 0, 0, 0, 0, 1, 0, 0, 'Color', 'k', 'LineWidth', 1.0, 'MaxHeadSize', 0.7);
    quiver3(at, 0, 0, 0, 0, 0, 1, 0, 'Color', 'k', 'LineWidth', 1.0, 'MaxHeadSize', 0.7);
    text(at, 1.3, 0, 0, '$x$', 'Interpreter', 'latex', 'FontSize', fs - 1, 'HorizontalAlignment', 'center');
    text(at, 0, 1.3, 0, '$y$', 'Interpreter', 'latex', 'FontSize', fs - 1, 'HorizontalAlignment', 'center');
    text(at, 0, 0, 1.3, '$z$', 'Interpreter', 'latex', 'FontSize', fs - 1, 'HorizontalAlignment', 'center');
    axis(at, 'equal'); axis(at, 'off'); view(at, -32, 32);
    xlim(at, [-0.3 1.6]); ylim(at, [-0.3 1.6]); zlim(at, [-0.3 1.6]);
end
export_fig2(fig, fullfile(out_dir, 'modes_3D'), false);

%% =====================================================================
function K = skew(r)
    K = [0 -r(3) r(2); r(3) 0 -r(1); -r(2) r(1) 0];
end

function export_fig2(fig, base, vector)
% The deformed meshes have thousands of edges: as vectors the PDF is >16 MB,
% so the modes are embedded as a 300 dpi image.
    if vector, ct = 'vector'; else, ct = 'image'; end
    exportgraphics(fig, [base '.pdf'], 'ContentType', ct, 'Resolution', 300);
    exportgraphics(fig, [base '.png'], 'Resolution', 300);
    fprintf('  %s.{pdf,png}\n', base);
end
