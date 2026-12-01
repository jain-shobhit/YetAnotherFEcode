%% =====================================================================
%  SUMMARY TABLE of the interface reduction - Section "Two-Dimensional Structures"
%
%  Tracking time [us] of the CMS at m*, IR and IR-SC, one row per
%  configuration and method. V1 and V2 have different n_L, but the same
%  fractions of the interface DOFs: n_L / n_b = 0.15, 0.30, 0.50 (V1: 4, 8,
%  13 of 26; V2: 32, 64, 106 of 212). The columns are those three fractions.
%  Two tables, 1 % band and 10 % band. Read from val_2d_ir_data_<cfg>.mat,
%  written by test_04_irFigure. Writes figures/val_2d_ir_table_{1,10}.tex
%  (booktabs) and prints them.
%
%  Mesh names follow the thesis: V1 = DummyStructureAbaqus_V4, V2 = _V5.
% =====================================================================
clear; clc;

test_root = fileparts(mfilename('fullpath'));
fig_dir = fullfile(test_root, 'figures');

tags  = {'V1_dir000', 'V1_dir045', 'V2_dir000', 'V2_dir045'};
names = {'V1, $0^\circ$', 'V1, $45^\circ$', 'V2, $0^\circ$', 'V2, $45^\circ$'};
n_b   = [26 26 212 212];
methods = {'CB', 'Rubin'}; mlabel = {'CB', 'RM'};
fracs = [0.15 0.30 0.50];
bands = {'T1', '1'; 'T10', '10'};

for b = 1:size(bands, 1)
    q = bands{b, 1};
    rows = {};
    for t = 1:numel(tags)
        L = load(fullfile(fig_dir, ['val_2d_ir_data_' tags{t} '.mat']), 'S');
        for j = 1:numel(methods)
            s = L.S.(methods{j});
            r = {sprintf('%.0f', s.base.(q))};
            for f = fracs
                [~, i] = min(abs(s.n_L / n_b(t) - f));
                r(end+1:end+2) = {sprintf('%.0f', s.IR.(q)(i)), sprintf('%.0f', s.SC.(q)(i))}; %#ok<AGROW>
            end
            rows(end+1, :) = [{names{t}, mlabel{j}}, r]; %#ok<AGROW>
        end
    end

    fprintf('\nTracking time within %s %% [us]\n', bands{b, 2});
    fprintf('%-14s %-3s %5s | %5s %5s | %5s %5s | %5s %5s\n', 'config', '', 'CMS', 'IR', 'SC', 'IR', 'SC', 'IR', 'SC');
    for k = 1:size(rows, 1), fprintf('%-14s %-3s %5s | %5s %5s | %5s %5s | %5s %5s\n', rows{k, :}); end

    fid = fopen(fullfile(fig_dir, sprintf('val_2d_ir_table_%s.tex', bands{b, 2})), 'w');
    fprintf(fid, '\\begin{tabular}{llr rr rr rr}\n\\toprule\n');
    fprintf(fid, ' & & & \\multicolumn{6}{c}{$n_L / n_b$} \\\\\n\\cmidrule(lr){4-9}\n');
    fprintf(fid, ' & & & \\multicolumn{2}{c}{0.15} & \\multicolumn{2}{c}{0.30} & \\multicolumn{2}{c}{0.50} \\\\\n');
    fprintf(fid, '\\cmidrule(lr){4-5} \\cmidrule(lr){6-7} \\cmidrule(lr){8-9}\n');
    fprintf(fid, 'Configuration & ROM & CMS & IR & IR-SC & IR & IR-SC & IR & IR-SC \\\\\n\\midrule\n');
    for k = 1:size(rows, 1)
        if k > 1 && mod(k, 2) == 1, fprintf(fid, '\\addlinespace\n'); end
        name = rows{k, 1}; if mod(k, 2) == 0, name = ''; end
        fprintf(fid, '%s & %s \\\\\n', name, strjoin(rows(k, 2:end), ' & '));
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end
if exist(fullfile(fig_dir, 'val_2d_ir_table.tex'), 'file'), delete(fullfile(fig_dir, 'val_2d_ir_table.tex')); end
