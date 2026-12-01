%% =====================================================================
%  COMPUTATIONAL COST TABLE - Section "Two-Dimensional Structures"
%
%  Per configuration: the FOM; MT at m = m*_RM (modal truncation, size m);
%  then CB and RM, each with the CMS ROM with the unreduced interface at its
%  m* and the IR and IR-SC ROMs at one n_L. Columns: m, n_B, n_L (-- where
%  the model has no such block), reduced size, integration step h, total
%  integration time, time per step, speedup with respect to the FOM and to
%  the CMS ROM of the same method (the MT row refers to the RM at the same m).
%
%  Source: cpu_time of the saved runs (wall-clock tic/toc of the time
%  integration only, on the same host PC_DI_GABRIELE) and ir_info.T for the
%  sizes. Steps: tmax / h of each row. Every 2D FOM was integrated at
%  h = 0.25 ns; the ROMs at the h_int of the folder (0.125 ns in a folder
%  whose name ends in _h0125, where the FOM file is the 0.25 ns run copied
%  in). The speedups are ratios of total times, so they include the
%  difference in step when there is one. The campaign was not run as a
%  timing benchmark: the numbers carry the load of the machine and the
%  number of Newton iterations of each trajectory.
%
%  Writes figures/val_2d_cost_table_main.tex (V2 at 45 deg, for the text) and
%  figures/val_2d_cost_table_appendix.tex (the other three), and prints the table.
%  Mesh names follow the thesis: V1 = DummyStructureAbaqus_V4, V2 = _V5.
% =====================================================================
clear; clc;

test_root = fileparts(mfilename('fullpath'));
res = fullfile(test_root, 'results', 'THESIS');
out_dir = fullfile(test_root, 'figures');

folders = {'Campaign2D_B15F_V4_dir000', 'Campaign2D_B15F_V4_dir045', ...
           'Campaign2D_B15F_V5_dir000', 'Campaign2D_B15F_V5_dir045_m50'};
% V2 at 45 deg: IR and IR-SC at m* = 50 for CB and RM (test_04_rerunV2_45_m50).
names   = {'V1, $0^\circ$', 'V1, $45^\circ$', 'V2, $0^\circ$', 'V2, $45^\circ$'};
n_L     = [8 8 16 16];              % one n_L per model, where IR-SC first tracks like the CMS
methods = {'CB', 'Rubin'}; mlabel = {'CB', 'RM'};

rows = {};
for k = 1:numel(folders)
    d = fullfile(res, folders{k});
    C = load(fullfile(d, 'run_config.mat'), 'cfg', 'n_dofs_fom', 'contact_dofs');
    C.n_bnd_dofs = C.contact_dofs;
    h_rom = C.cfg.h_int;
    h_fom = 0.25e-9;                            % every 2D FOM, see the header
    n_B   = numel(C.n_bnd_dofs);
    F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'), 'cpu_time');
    blk = {};          % rows of this model: {label, m, n_B, n_L, size, h, time}
    blk(end+1, :) = {'FOM', NaN, NaN, NaN, C.n_dofs_fom, h_fom, F.cpu_time};
    t_cms = struct();
    for j = 1:numel(methods)
        m = methods{j};
        f = dir(fullfile(d, sprintf('ROM_%sIRGGA_Phi*_CC%03d_Q1000_K10.mat', m, n_L(k))));
        tk = regexp(f(1).name, '_Phi(\d+)_', 'tokens', 'once'); phi = str2double(tk{1});
        Rc = load(fullfile(d, sprintf('ROM_%sGA_Phi%03d_Q1000_K10.mat', m, phi)), 'cpu_time');
        Ri = load(fullfile(d, f(1).name), 'cpu_time', 'ir_info');
        Rs = load(fullfile(d, sprintf('ROM_%sIRGSCGA_Phi%03d_CC%03d_Q1000_K10.mat', m, phi, n_L(k))), 'cpu_time', 'ir_info');
        t_cms.(m) = Rc.cpu_time;
        if j == 2                               % MT at the m* of RM, before the CB/RM blocks
            Rm = load(fullfile(d, sprintf('ROM_MTGA_Phi%03d_Q1000_K10.mat', phi)), 'cpu_time');
            blk = [blk(1, :); {'MT', phi, NaN, NaN, phi, h_rom, Rm.cpu_time}; blk(2:end, :)];
        end
        blk(end+1, :) = {mlabel{j}, phi, n_B, NaN, size(Ri.ir_info.T, 1), h_rom, Rc.cpu_time}; %#ok<AGROW>
        blk(end+1, :) = {[mlabel{j} '-IR'], phi, NaN, n_L(k), size(Ri.ir_info.T, 2), h_rom, Ri.cpu_time}; %#ok<AGROW>
        blk(end+1, :) = {[mlabel{j} '-IR-SC'], phi, NaN, n_L(k), size(Rs.ir_info.T, 2), h_rom, Rs.cpu_time}; %#ok<AGROW>
    end
    % the blocks were appended CB first, so MT sits between FOM and CB: reference CMS per row
    ref = [NaN, t_cms.Rubin, repmat(t_cms.CB, 1, 3), repmat(t_cms.Rubin, 1, 3)];
    for i = 1:size(blk, 1)
        t = blk{i, 7}; h = blk{i, 6};
        steps = round(C.cfg.tmax / h);
        sp_cms = '--';
        if i > 1, sp_cms = sprintf('%.1f', ref(i) / t); end
        sp_fom = '--';
        if i > 1, sp_fom = sprintf('%.1f', F.cpu_time / t); end
        rows(end+1, :) = {names{k}, blk{i, 1}, num(blk{i, 2}), num(blk{i, 3}), num(blk{i, 4}), ...
            sprintf('%d', blk{i, 5}), sprintf('%g', 1e9 * h), t_total(t), ...
            ms_step(1e3 * t / steps), sp_fom, sp_cms}; %#ok<AGROW>
    end
end

fprintf('%-14s %-9s %4s %4s %4s %6s %6s %9s %9s %8s %8s\n', 'Model', 'ROM', 'm', 'n_B', 'n_L', ...
    'Size', 'h[ns]', 'total[s]', 'ms/step', 'x FOM', 'x CMS');
for i = 1:size(rows, 1)
    fprintf('%-14s %-9s %4s %4s %4s %6s %6s %9s %9s %8s %8s\n', rows{i, :});
end

per = size(rows, 1) / numel(folders);
hdr = ['$m$ & $n_B$ & $n_L$ & Size & $h$ [ns] & Total [s] & ms/step & ' ...
       '$\times_{\mathrm{FOM}}$ & $\times_{\mathrm{CMS}}$ \\'];
eol = ' \\';                        % LaTeX row end; written with %s so no escape is interpreted

% main text: V2 at 45 deg only, so no Model column (the caption names it)
main = rows((numel(folders) - 1) * per + 1:end, :);
fid = fopen(fullfile(out_dir, 'val_2d_cost_table_main.tex'), 'w');
wl(fid, '\begin{tabular}{lccccccccc}'); wl(fid, '\toprule');
wl(fid, ['ROM & ' hdr]); wl(fid, '\midrule');
for i = 1:size(main, 1)
    if i == 3 || i == 6, wl(fid, '\addlinespace'); end    % before the CB and RM blocks
    wl(fid, [strjoin(main(i, 2:end), ' & ') eol]);
end
wl(fid, '\bottomrule'); wl(fid, '\end{tabular}');
fclose(fid);

% appendix: the other three configurations
app = rows(1:(numel(folders) - 1) * per, :);
fid = fopen(fullfile(out_dir, 'val_2d_cost_table_appendix.tex'), 'w');
wl(fid, '\begin{tabular}{llccccccccc}'); wl(fid, '\toprule');
wl(fid, ['Model & ROM & ' hdr]); wl(fid, '\midrule');
for i = 1:size(app, 1)
    if i > 1 && mod(i - 1, per) == 0, wl(fid, '\addlinespace'); end
    r = app(i, :); if mod(i - 1, per) ~= 0, r{1} = ''; end
    wl(fid, [strjoin(r, ' & ') eol]);
end
wl(fid, '\bottomrule'); wl(fid, '\end{tabular}');
fclose(fid);
if exist(fullfile(out_dir, 'val_2d_cost_table.tex'), 'file'), delete(fullfile(out_dir, 'val_2d_cost_table.tex')); end
fprintf('  %s\n  %s\n', fullfile(out_dir, 'val_2d_cost_table_main.tex'), fullfile(out_dir, 'val_2d_cost_table_appendix.tex'));

function wl(fid, s)
    fprintf(fid, '%s\n', s);
end

function s = num(x)
% Integer column, or -- where the model has no such block.
    if isnan(x), s = '--'; else, s = sprintf('%d', x); end
end

function s = t_total(t)
% Total integration time in s, thousands separated as in the thesis.
    if t >= 1000
        s = regexprep(sprintf('%.0f', t), '(\d)(?=(\d{3})+$)', '$1\\,');
    elseif t >= 10
        s = sprintf('%.1f', t);
    else
        s = sprintf('%.2f', t);
    end
end

function s = ms_step(t)
% Time per step in ms, with the digits that its size deserves.
    if t >= 100
        s = sprintf('%.0f', t);
    elseif t >= 1
        s = sprintf('%.1f', t);
    else
        s = sprintf('%.2g', t);
    end
end
