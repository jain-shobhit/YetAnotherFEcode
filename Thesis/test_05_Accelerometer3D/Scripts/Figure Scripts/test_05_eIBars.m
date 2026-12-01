%% =====================================================================
%  IMPULSE ERROR BARS - single-column figure for the executive summary
%
%  Replaces the e_I table: two groups, "Coarse, case D" and "Fine, case F",
%  three bars each (MT, RM-IR, RM-IR-SC). e_I = ||I - I_ref|| / ||I_ref|| over
%  all the contact nodes on the short window T_s, same data, window and
%  reference as test_05_impulseMaps (D: FOM, T_s = 2 us; F: RM m = 500, T_s = 3 us).
%  Colours as in summary_transient (MT blue, RM-IR purple, RM-IR-SC dark red).
%  Output: summary_eI_bars.{pdf,png}, 8.2 x 4 cm.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
addpath(fullfile(test_root, '..', 'Src'));
cd(test_root);

res = fullfile(test_root, 'results', 'THESIS');
out_dir = fullfile(test_root, 'figures');
fom = 'FOMGA_Q5_K0.003125.mat';
cases = struct( ...
    'name', {'Coarse, case D', 'Fine, case F'}, ...
    'dir',  {'Campaign3D_Sim1_h025', 'CampaignFine_F1'}, ...
    'ref',  {fom, 'ROM_RubinGA_Phi500_Q5_K0.000643.mat'}, ...
    'k',    {'0.003125', '0.000643'}, ...
    'm',    {1000, 500}, ...
    'n_L',  {64, 87}, ...
    'T_s',  {2e-6, 3e-6});
col = [0.165 0.471 0.839; 0.58 0.24 0.69; 0.70 0.05 0.10];      % MT, RM-IR, RM-IR-SC
leg = {'MT', 'RM-IR', 'RM-IR-SC'};
fs = 7;

E = zeros(numel(cases), 3);
for c = 1:numel(cases)
    C = cases(c);
    d = fullfile(res, C.dir);
    files = {C.ref, sprintf('ROM_MTGA_Phi%d_Q5_K%s.mat', C.m, C.k), ...
             sprintf('ROM_RubinIRGGA_Phi%d_CC%03d_Q5_K%s.mat', C.m, C.n_L, C.k), ...
             sprintf('ROM_RubinIRGSCGA_Phi%d_CC%03d_Q5_K%s.mat', C.m, C.n_L, C.k)};
    I = cell(1, 4);
    for k = 1:4
        L = load(fullfile(d, files{k}), 'contact_force');
        I{k} = node_impulse(L.contact_force, C.T_s);
    end
    for k = 2:4, E(c, k - 1) = 100 * norm(I{k} - I{1}) / norm(I{1}); end
    fprintf('%s: MT %.3g, RM-IR %.3g, RM-IR-SC %.3g %%\n', C.name, E(c, :));
end

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 8.2 4]);
ax = axes(fig); hold(ax, 'on');
b = bar(ax, E, 0.8, 'EdgeColor', 'none');
for k = 1:3, b(k).FaceColor = col(k, :); b(k).BaseValue = 1e-2; end
for k = 1:3
    for c = 1:numel(cases)
        text(ax, b(k).XEndPoints(c), E(c, k) * 1.2, num(E(c, k)), 'FontSize', fs, 'Interpreter', 'latex', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end
set(ax, 'YScale', 'log', 'XTick', 1:numel(cases), 'XTickLabel', {cases.name}, 'FontSize', fs, ...
    'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 0.6, 'YGrid', 'on', 'GridAlpha', 0.12, ...
    'YMinorGrid', 'off', 'YMinorTick', 'off', 'Layer', 'top');
ylim(ax, [1e-2, 10^ceil(log10(max(E(:)) * 6))]);
ylabel(ax, '$e_I$ [\%]', 'Interpreter', 'latex', 'FontSize', fs);
lg = legend(ax, b, leg, 'Interpreter', 'latex', 'FontSize', fs, 'Orientation', 'horizontal', 'Box', 'off');
lg.ItemTokenSize = [10 6]; lg.Location = 'northoutside';
if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
base = fullfile(out_dir, 'summary_eI_bars');
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [base '.png'], 'Resolution', 300);
fprintf('Saved %s.{pdf,png}\n', base);

%% =====================================================================
function s = num(v)
    if v >= 9.95, s = sprintf('%.0f', v); elseif v >= 0.995, s = sprintf('%.1f', v); else, s = sprintf('%.2f', v); end
end

function I = node_impulse(cf, T)
    t = cf.t(:)'; dt = t(2) - t(1);
    I = dt * full(sum(cf.F(:, t <= T + 1e-12), 2));
end
