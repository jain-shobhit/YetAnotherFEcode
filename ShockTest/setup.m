function setup()
%SETUP Add ShockTest and the YaFEc engine to the MATLAB path.
%
%   Run once per session. Only YaFEc's src/ and external/ are added: the
%   thesis library (Thesis/Src) is deliberately left out.

    root = fileparts(mfilename('fullpath'));
    addpath(root);

    if isempty(which('KirchoffMaterial'))
        yafec = fileparts(root);
        addpath(genpath(fullfile(yafec, 'src')));
        addpath(genpath(fullfile(yafec, 'external')));
    end
end
