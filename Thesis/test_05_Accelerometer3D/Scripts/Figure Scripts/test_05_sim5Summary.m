function test_05_sim5Summary()
% Sim5 against Rubin phi 500 (full interface): GRE on 0-2 us, 0-4 us and the
% whole 8 us, tracking time within 1 %, online cost. Plus a figure.
root = 'C:/Users/gabri/Desktop/TDK/YaFEc/Thesis/test_05_Accelerometer3D/results/Sim_5';
out  = fullfile(root, 'PP_ref_RubinGA_Phi500_Q5_K0.000643');
ref  = load(fullfile(root, 'Shock3D_1000000g_8.0e-06s_2026-10-17_00-15', ...
    'ROM_RubinGA_Phi500_Q5_K0.000643.mat'), 't', 'y_contact', 'cpu_time');
t = 1e6 * ref.t(:)'; Yr = stack(ref.y_contact);
nrm = max(sqrt(sum(Yr.^2, 1)));
win = {t <= 2, t <= 4, true(size(t))};
T = readtable(fullfile(out, 'summary_full.csv'), 'TextType', 'string');
f = [dir(fullfile(root, '*', 'ROM_MTGA_*.mat')); dir(fullfile(root, '*', 'ROM_RubinIRG*.mat'))];
rows = {};
for k = 1:numel(f)
    S = load(fullfile(f(k).folder, f(k).name), 'y_contact', 'cpu_time', 'n_modes', 'n_cc');
    Y = stack(S.y_contact);
    g = cellfun(@(w) 100 * norm(Yr(:, w) - Y(:, w), 'fro') / norm(Yr(:, w), 'fro'), win);
    gt = 100 * sqrt(sum((Yr - Y).^2, 1)) / nrm;
    i1 = find(gt > 1, 1); if isempty(i1), tt = t(end); else, tt = t(i1); end
    m = regexp(f(k).name, '^ROM_([A-Za-z]+)GA_', 'tokens', 'once'); m = m{1};
    ncc = 0; if isfield(S, 'n_cc'), ncc = S.n_cc; end
    rows(end+1, :) = {m, S.n_modes, ncc, g(1), g(2), g(3), tt, S.cpu_time}; %#ok<AGROW>
end
R = cell2table(rows, 'VariableNames', {'method', 'phi', 'n_cc', 'gre_0_2us', 'gre_0_4us', ...
    'gre_0_8us', 't_track1_us', 'cpu_s'});
R.method = string(R.method);
R = sortrows(R, {'method', 'phi', 'n_cc'});
writetable(R, fullfile(out, 'summary_windows.csv'));
fprintf('\nReference Rubin phi 500, full interface (online %.0f s = %.1f h)\n', ref.cpu_time, ref.cpu_time / 3600);
fprintf('%-10s %5s %5s | %9s %9s %9s | %8s | %8s %7s\n', 'method', 'phi', 'n_cc', ...
    'GRE 0-2', 'GRE 0-4', 'GRE 0-8', 'track 1%', 'cpu [s]', 'speedup');
for i = 1:height(R)
    fprintf('%-10s %5d %5d | %8.3f%% %8.3f%% %8.2f%% | %6.2f us | %8.0f %6.0fx\n', char(R.method(i)), R.phi(i), ...
        R.n_cc(i), R.gre_0_2us(i), R.gre_0_4us(i), R.gre_0_8us(i), R.t_track1_us(i), R.cpu_s(i), ...
        ref.cpu_time / R.cpu_s(i));
end

% --- figure: GRE 0-4 us and tracking time against n_cc ---
col = struct('IR', [0.922 0.408 0.204], 'SC', [0.165 0.471 0.839], 'MT', [0.45 0.45 0.45]);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 16 7], 'Visible', 'off');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    for m = {'RubinIRG', 'RubinIRGSC'}
        for phi = [500 1000]
            s = R(R.method == m{1} & R.phi == phi, :);
            if strcmp(m{1}, 'RubinIRG'), c = col.IR; nm = 'IR'; else, c = col.SC; nm = 'IR+SC'; end
            if phi == 500, ls = '-'; mf = c; else, ls = '--'; mf = 'w'; end
            if p == 1, y = s.gre_0_2us; else, y = s.t_track1_us; end
            plot(ax, s.n_cc, y, ls, 'Color', c, 'LineWidth', 1.2, 'Marker', 'o', ...
                'MarkerSize', 4.5, 'MarkerFaceColor', mf, ...
                'DisplayName', sprintf('%s, $\\phi = %d$', nm, phi));
        end
    end
    mt = R(R.method == "MT", :);
    for i = 1:height(mt)
        if p == 1, y = mt.gre_0_2us(i); else, y = mt.t_track1_us(i); end
        yline(ax, y, ':', 'Color', col.MT, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    end
    plot(ax, NaN, NaN, ':', 'Color', col.MT, 'DisplayName', 'MT, $\phi = 500, 1000$');
    set(ax, 'XScale', 'log', 'XTick', [22 44 87 175 351 702 1405], 'XMinorTick', 'off', ...
        'FontSize', 8, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on', ...
        'GridAlpha', 0.12);
    xlim(ax, [18 1700]);
    xlabel(ax, 'Interface modes $n_\mathrm{cc}$ (of 11240)', 'Interpreter', 'latex');
    if p == 1
        set(ax, 'YScale', 'log');
        ylabel(ax, 'GRE, 0--2 $\mu$s [\%]', 'Interpreter', 'latex');
        ylim(ax, [0.02 2]);
        title(ax, '(a) error over the first wave of impacts', 'Interpreter', 'latex', 'FontWeight', 'normal');
    else
        ylabel(ax, 'time within 1 \% [$\mu$s]', 'Interpreter', 'latex');
        title(ax, '(b) tracking time', 'Interpreter', 'latex', 'FontWeight', 'normal');
    end
    ax.TitleHorizontalAlignment = 'left';
    if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
    if p == 1
        lg = legend(ax, 'Interpreter', 'latex', 'FontSize', 7, 'Orientation', 'horizontal', 'NumColumns', 5, 'Box', 'off');
        lg.Layout.Tile = 'north';
    end
end
exportgraphics(fig, fullfile(out, 'Sim5_IR_vs_IRSC.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(out, 'Sim5_IR_vs_IRSC.pdf'), 'ContentType', 'vector');
fprintf('Saved %s\n', fullfile(out, 'Sim5_IR_vs_IRSC.png'));
end
function Y = stack(yc)
    Y = [];
    for f = sort(fieldnames(yc))'
        Y = [Y; yc.(f{1}).normal]; %#ok<AGROW>
    end
end
