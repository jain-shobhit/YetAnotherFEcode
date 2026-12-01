%% =====================================================================
%  SC DAMPING GRE - IR vs IR+SC against n_cc, two dampings
%
%  V5, shock at 45 deg, Rubin phi = 200, global interface reduction, GRE over
%  the first 12 us (same definition as test_04_postProcessing: the contact
%  DOFs along each face's direction, Frobenius norm over time).
%    campaign damping   Rayleigh on modes 1-2, Q = 1000: truncated CC
%                       overdamped (zeta 6-68). First 12 us of the campaign
%                       run, identical to a 12 us run (fixed-step scheme).
%    low beta           Q = 1000 at f1, Q = 5 at 1.85 GHz, beta ~1.7e-11 s as
%                       in the 3D model: truncated CC underdamped (zeta < 0.1)
%
%  Output: figures/sc_damping_gre_ncc.{pdf,png} and the table in the console.
% =====================================================================
clear; close all; clc;

test_root = fileparts(mfilename('fullpath'));
cd(test_root);

sets = { 'archive_2026-10-18/Campaign2D_V5_dir45_genalpha', 'campaign damping', [0.55 0.55 0.55]
         'SCtest_V5_dir45_lowbeta_12us', 'low $\beta$ (3D-like)', [0.165 0.471 0.839] };
phi = 200; t_end = 12e-6; fs = 8;
out = fullfile(test_root, 'figures', 'sc_damping_gre_ncc');

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 11 7.5]);
ax = axes(fig); hold(ax, 'on');
fprintf('\nGRE over 0-12 us [%%], V5 45 deg, Rubin phi %d\n', phi);
fprintf('%-18s %6s %10s %10s %8s\n', 'damping', 'n_cc', 'IR', 'IR+SC', 'IR/IR+SC');
for s = 1:size(sets, 1)
    d = fullfile(test_root, 'results', sets{s, 1});
    C = load(fullfile(d, 'run_config.mat'), 'Interfaces', 'active_labels');
    F = load(fullfile(d, 'FOMGA_Q1000_K10.mat'));
    keep = F.t(:)' <= t_end + 1e-12;
    Yf = stack(F.y_contact, C, keep);

    base = load(fullfile(d, sprintf('ROM_RubinGA_Phi%03d_Q1000_K10.mat', phi)));
    g_base = gre(Yf, stack(base.y_contact, C, keep));

    cc = [8 16 32 64 106 212];
    g_ir = nan(size(cc)); g_sc = nan(size(cc));
    for i = 1:numel(cc)
        f = fullfile(d, sprintf('ROM_RubinIRGGA_Phi%03d_CC%03d_Q1000_K10.mat', phi, cc(i)));
        if isfile(f), r = load(f); g_ir(i) = gre(Yf, stack(r.y_contact, C, keep)); end
        f = fullfile(d, sprintf('ROM_RubinIRGSCGA_Phi%03d_CC%03d_Q1000_K10.mat', phi, cc(i)));
        if isfile(f), r = load(f); g_sc(i) = gre(Yf, stack(r.y_contact, C, keep)); end
        fprintf('%-18s %6d %10.4f %10.4f %8.1f\n', erase(sets{s, 2}, {'$', '\'}), cc(i), ...
            g_ir(i), g_sc(i), g_ir(i) / g_sc(i));
    end

    % Low beta, IR at n_cc = 64: at h = 0.5 ns the rebound comes out 35 % slow,
    % at h = 0.25 ns 0.46 % (n_cc = 32 unchanged, -1.49 % vs -1.48 %). With the
    % CC modes underdamped the stiff uncorrected contact is under-resolved at
    % 0.5 ns, so that one point is taken from the half-step run and marked.
    h_fix = [];
    d_h = fullfile(test_root, 'results', [sets{s, 1} '_h025']);
    if isfolder(d_h)
        r = load(fullfile(d_h, sprintf('ROM_RubinIRGGA_Phi%03d_CC064_Q1000_K10.mat', phi)));
        i64 = find(cc == 64);
        fprintf('%-18s %6d %10.4f   (IR at h = 0.25 ns, replaces %.4f)\n', '', 64, ...
            gre(Yf, stack(r.y_contact, C, keep)), g_ir(i64));
        g_ir(i64) = gre(Yf, stack(r.y_contact, C, keep));
        h_fix = i64;
    end
    fprintf('%-18s %6s %10.4f   (Rubin without interface reduction)\n', '', '-', g_base);

    c = sets{s, 3};
    yline(ax, g_base, ':', 'Color', c, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    plot(ax, cc, g_ir, '-', 'Color', c, 'LineWidth', 1.2, 'Marker', 'o', 'MarkerSize', 4.5, ...
        'MarkerFaceColor', c, 'DisplayName', ['IR, ' sets{s, 2}]);
    if ~isempty(h_fix)
        plot(ax, cc(h_fix), g_ir(h_fix), 'p', 'Color', 'k', 'MarkerSize', 9, ...
            'LineWidth', 0.8, 'DisplayName', 'IR at $h = 0.25$ ns');
    end
    ok = ~isnan(g_sc);
    plot(ax, cc(ok), g_sc(ok), '--', 'Color', c, 'LineWidth', 1.2, 'Marker', 'o', ...
        'MarkerSize', 4.5, 'MarkerFaceColor', 'w', 'DisplayName', ['IR+SC, ' sets{s, 2}]);
end
plot(ax, NaN, NaN, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0, 'DisplayName', 'no IR');
set(ax, 'XScale', 'log', 'YScale', 'log', 'XTick', [8 16 32 64 106 212], 'XMinorTick', 'off', ...
    'XMinorGrid', 'off', 'YTick', 10.^(-7:1:1));
xlim(ax, [8/1.2 212*1.2]); ylim(ax, [1e-7 1e1]);
xlabel(ax, 'Interface modes $n_\mathrm{cc}$', 'Interpreter', 'latex');
ylabel(ax, 'GRE, 0--12 $\mu$s [\%]', 'Interpreter', 'latex');
legend(ax, 'Interpreter', 'latex', 'FontSize', fs - 1, 'Location', 'southwest', 'Box', 'off');
set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top', ...
    'LineWidth', 0.6, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'MinorGridAlpha', 0.06);
if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
exportgraphics(fig, [out '.png'], 'Resolution', 300);
fprintf('Saved %s.{pdf,png}\n', out);

function g = gre(Yf, Yr)
    g = 100 * norm(Yf - Yr, 'fro') / norm(Yf, 'fro');
end
function Y = stack(yc, C, keep)
% Each face along its own direction, as in test_04_postProcessing.
    ax = {'X', 'Y'};
    Y = [];
    for f = C.active_labels(:)'
        Y = [Y; yc.(f{1}).(ax{C.Interfaces.(f{1}).dir})(:, keep)]; %#ok<AGROW>
    end
end
