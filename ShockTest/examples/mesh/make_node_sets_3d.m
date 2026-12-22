%MAKE_NODE_SETS_3D Save the contact and anchor node sets in the 3D mesh files.
%
% Run once per mesh, and again whenever a mesh is regenerated: the node IDs
% hold for that mesh only. The examples then load the sets with the mesh.
% Sets: stop_A_top, stop_A_bot, ... stop_D_bot and anchor. Coordinates in um.

clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  setup();

meshes = {'Accel3D_V1.mat', 'Accel3D_V1_F.mat'};            % coarse, fine

tol  = 1e-3;
box  = @(x, y, z) [x(1)-tol x(2)+tol; y(1)-tol y(2)+tol; z-tol z+tol];
tabs = {'A', [-202.875 -172.875], [-115.000 -105.000]      % name, x range, y range
        'B', [ 172.875  202.875], [-115.000 -105.000]
        'C', [-151.350 -121.350], [ 139.825  149.825]
        'D', [ 162.875  192.875], [ 139.825  149.825]};
faces = {'top', 30.3                                       % face, z
         'bot',  0.0};

for m = 1:numel(meshes)
    file  = fullfile(here, meshes{m});
    model = shocktest.Model(file, 'WED15');
    for i = 1:size(tabs, 1)
        for f = 1:size(faces, 1)
            model.addNodeSet(['stop_' tabs{i,1} '_' faces{f,1}], box(tabs{i,2}, tabs{i,3}, faces{f,2}));
        end
    end
    % Anchors: the two clamped levels of the frame
    model.addNodeSet('anchor', [-inf inf; -inf inf; 52.3-tol 52.3+tol], ...
                               [-inf inf; -inf inf; -2.18-tol -2.18+tol]);

    nodeSets = model.nodeSets;
    save(file, 'nodeSets', '-append');

    fprintf('%s\n', meshes{m});
    for name = fieldnames(nodeSets)'
        fprintf('  %-11s %5d nodes\n', name{1}, numel(nodeSets.(name{1})));
    end
end
