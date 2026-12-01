%% =====================================================================
%  TRANSIENT FIGURE - single-column version for the executive summary
%
%  V2 at 45 deg, RM at m* = 50, n_L = 16, 125 us window. Two panels, 8.5 cm wide:
%    (a) normal displacement of the contact node of interface R with the largest
%        penetration (the impacts show best there: MT, RM-IR and RM-IR-SC
%        separate clearly from the FOM)
%    (b) e(t), error on all the contact nodes, log scale
%  Shared x axis, one legend on one row above the panels. Same data as
%  test_04_transientFigure (val_2d_transient_un_full). Output: summary_transient.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

%% --- Configuration ----------------------------------------------------
folder = 'Campaign2D_B15F_V5_dir045_m50';
method = 'Rubin'; phi = 50; n_L = 16;    % m* = 50 (test_04_rerunV2_45_m50)
face = 'R';
t_end  = 125e-6;
out_dir = fullfile(test_root, 'figures');
fs = 7;
panel = 'abcdefg';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

% series: legend label, colour, line style, line width (drawn in the order of keys)
S.FOM = {'FOM',                          [0.10 0.10 0.10],     '-',  1.7};
S.MT  = {'MT',   [0.165 0.471 0.839],  '-',  1.1};
S.RM  = {'RM',   [0.106 0.686 0.478],  '-',  1.1};
S.IR  = {'RM-IR',                        [0.835 0.369 0.000],  '--', 1.5};
S.SC  = {'RM-IR-SC',                     [0.000 0.620 0.870],  '--', 1.5};
S_g = S;                            % palette of the version with the full ROMs: no repeated hues
S_g.IR = {'RM-IR',                       [0.58 0.24 0.69],     '--', 1.2};   % purple
S_g.SC = {'RM-IR-SC',                    [0.70 0.05 0.10],     '--', 1.2};   % dark red
keys = {'FOM', 'MT', 'RM', 'IR', 'SC'}; pal = S_g;

%% --- Data -------------------------------------------------------------
d = fullfile(test_root, 'results', 'THESIS', folder);
C = load(fullfile(d, 'run_config.mat'), 'Interfaces');
F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'), 't', 'y_contact');
Y.FOM = F.y_contact;
Y.IR = getfield(load(fullfile(d, sprintf('ROM_%sIRGGA_Phi%03d_CC%03d_Q1000_K10.mat', method, phi, n_L)), 'y_contact'), 'y_contact');
Y.SC = getfield(load(fullfile(d, sprintf('ROM_%sIRGSCGA_Phi%03d_CC%03d_Q1000_K10.mat', method, phi, n_L)), 'y_contact'), 'y_contact');
Y.RM = getfield(load(fullfile(d, sprintf('ROM_%sGA_Phi%03d_Q1000_K10.mat', method, phi)), 'y_contact'), 'y_contact');
Y.MT = getfield(load(fullfile(d, sprintf('ROM_MTGA_Phi%03d_Q1000_K10.mat', phi)), 'y_contact'), 'y_contact');
keep = F.t(:)' <= t_end + 1e-12; tu = 1e6 * F.t(keep);
Yf = stack_all(F.y_contact, keep);
nf = max(sqrt(sum(stack_all(F.y_contact, true(size(F.t(:)'))).^2, 1)));

%% --- Figure -----------------------------------------------------------
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 8.5 5.0]);
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'none');
g = C.Interfaces.(face).gap_nodes(:);
[~, n] = max(max(F.y_contact.(face).normal(:, keep) - g, [], 2));
sg = 1;                                             % normal points to the wall: +x on R
ax1 = nexttile(tl); hold(ax1, 'on');
yline(ax1, sg * 1e6 * g(n), '-', 'Color', [0.72 0.72 0.72], 'LineWidth', 1.6, 'HandleVisibility', 'off');
for k = keys
    p = pal.(k{1});
    plot(ax1, tu, sg * 1e6 * Y.(k{1}).(face).normal(n, keep), p{3}, 'Color', p{2}, 'LineWidth', p{4}, 'DisplayName', p{1});
end
ylabel(ax1, '$u_x^{\mathrm{R}}$ [$\mu$m]', 'Interpreter', 'latex');
set(ax1, 'XTickLabel', []);
ax2 = nexttile(tl); hold(ax2, 'on');
for k = keys(2:end)
    p = pal.(k{1});
    e = 100 * sqrt(sum((Yf - stack_all(Y.(k{1}), keep)).^2, 1)) / nf;
    plot(ax2, tu, max(e, 1e-6), '-', 'Color', p{2}, 'LineWidth', 1.1);
end
yline(ax2, 1, '-', 'Color', [0.72 0.72 0.72], 'LineWidth', 1.0, 'HandleVisibility', 'off');
text(ax2, 78, 1.5, '1\,\%', 'Interpreter', 'latex', 'FontSize', fs, 'Color', [0.35 0.35 0.35], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
set(ax2, 'YScale', 'log', 'YTick', 10.^(-4:2:2), 'YMinorGrid', 'off', 'YMinorTick', 'off'); ylim(ax2, [1e-4 1e2]);
ylabel(ax2, '$e(t)$ [\%]', 'Interpreter', 'latex');
xlabel(ax2, 'Time [$\mu$s]', 'Interpreter', 'latex');
for a = [ax1 ax2]
    set(a, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
        'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
    if ~isempty(a.Toolbar), a.Toolbar.Visible = 'off'; end
end
text(ax1, 0.015, 0.93, '(a) right wall', 'Units', 'normalized', 'Interpreter', 'latex', 'FontSize', fs, ...
    'VerticalAlignment', 'top');
text(ax2, 0.015, 0.93, '(b) all contact nodes', 'Units', 'normalized', 'Interpreter', 'latex', 'FontSize', fs, ...
    'VerticalAlignment', 'top');
ylim(ax1, [-6.5 7]);
linkaxes([ax1 ax2], 'x'); xlim(ax2, [0 tu(end)]);
lg = legend(ax1, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off', 'NumColumns', 5);
lg.ItemTokenSize = [12 6]; lg.Location = 'northoutside';
base = fullfile(out_dir, 'summary_transient');
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [base '.png'], 'Resolution', 300);
fprintf('  %s.{pdf,png}\n', base);

%% =====================================================================
function Y = stack_all(yc, keep)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).X(:, keep); yc.(f{1}).Y(:, keep)]; %#ok<AGROW>
    end
end

function v = ternary(c, a, b)
    if c, v = a; else, v = b; end
end
