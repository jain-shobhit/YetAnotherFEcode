%% =====================================================================
%  BUMPSTOP DISCRETISATION - 3D accelerometer, coarse vs fine mesh
%
%    bumpstop_mesh   stopper A of the upper face (z = 30.3 um) seen from above:
%                    (a) coarse mesh Accel3D_V1, (b) fine mesh Accel3D_V1_F.
%                    Same window, same scale; the contact nodes of the
%                    stopper (stop_A_top) are marked, the faces of the upper
%                    surface around it are drawn.
%
%  Same model as test_05_main / test_05_main_cached: um / MPa / kg, WED15.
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
meshes  = {'Accel3D_V1.mat', 'Accel3D_V1_F.mat'};
mname   = {'coarse mesh', 'fine mesh'};
z_top = 30.3; tol = 1e-3;
sx = [-202.875 -172.875]; sy = [-115.000 -105.000];     % stopper A
marg = 8;                                               % window margin [um]
out_dir = fullfile(test_root, 'figures');
fs = 8; panel = 'abcd';
col_fill = 'w'; col_edge = [0.50 0.54 0.62];
col_node = [0.835 0.369 0.000];                         % colour of tab A
lw = [0.4 0.12]; msz = [3.4 0.7];                       % line width, marker size per mesh
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% --- Figure -----------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 6.2]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
box = @(x, y, z) [x(1)-tol x(2)+tol; y(1)-tol y(2)+tol; z-tol z+tol];
for p = 1:numel(meshes)
    S = FeStructure();
    S.mesh_file = meshes{p}; S.element_type = 'WED15';
    S.E = 168e3; S.nu = 0.23; S.rho = 2.33e-15;
    S.set_specs = struct('stop_A_top', struct('box', box(sx, sy, z_top)));
    S.build();
    X = S.nodes;
    [skin, ~] = getSkin3D(S.elements); skin = skin.';
    % faces lying on the upper surface and inside the window
    zs = reshape(X(skin, 3), size(skin));
    onTop = all(abs(zs - z_top) < 1e-2, 2);
    xs = reshape(X(skin, 1), size(skin)); ys = reshape(X(skin, 2), size(skin));
    inWin = any(xs > sx(1) - marg & xs < sx(2) + marg & ys > sy(1) - marg & ys < sy(2) + marg, 2);
    fprintf('sizes %s %s %s\n', mat2str(size(skin)), mat2str(size(onTop)), mat2str(size(inWin)));
    f = skin(onTop & inWin, :);
    n = S.node_sets.stop_A_top;
    ax = nexttile(tl); hold(ax, 'on');
    patch(ax, 'Faces', f, 'Vertices', X, 'FaceColor', col_fill, 'EdgeColor', col_edge, 'LineWidth', lw(p));
    plot3(ax, X(n, 1), X(n, 2), X(n, 3) + 0.1, 'o', 'Color', col_node, 'MarkerFaceColor', col_node, ...
        'MarkerSize', msz(p), 'LineStyle', 'none');
    plot3(ax, sx([1 2 2 1 1]), sy([1 1 2 2 1]), z_top * ones(1, 5) + 0.1, '-', 'Color', col_node, 'LineWidth', 0.8);
    axis(ax, 'equal'); axis(ax, 'off'); view(ax, 0, 90);
    xlim(ax, sx + [-marg marg]); ylim(ax, sy + [-marg marg]);
    title(ax, sprintf('(%s) %s, %d nodes', panel(p), mname{p}, numel(n)), ...
        'Interpreter', 'latex', 'FontSize', fs, 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
    fprintf('%s: %d contact nodes, %d faces in window, %d nodes, %d elements\n', ...
        mname{p}, numel(n), size(f, 1), size(X, 1), size(S.elements, 1));
end
exportgraphics(fig, fullfile(out_dir, 'bumpstop_mesh.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out_dir, 'bumpstop_mesh.png'), 'Resolution', 300);
