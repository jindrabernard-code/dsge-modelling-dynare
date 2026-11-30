%% PART 2 - Nonlinear model3.mod (habit formation): sensitivity to the habit parameter phi
%   (a) IRFs to a 1% TFP shock for three values of phi    -> COMPARE_HABIT_IRFs.m
%   (b) initial and peak IRF of C, L, I on a grid of phi  -> model3_sensitive_analysis.mod
%   (c) steady states of C, L, I on a grid of phi + pairwise scatter plots
% Output: figures in ./figures (PNG) and all numbers in part2_results.mat

%% PART 0 - Clean workspace and set Dynare path
clc; clear; close all;
cd(fileparts(mfilename('fullpath')));            % run from the folder of this script
if isempty(which('dynare'))
    addpath('C:\dynare\6.2\matlab')              % adjust to the local Dynare installation
end
if ~isfolder('figures'), mkdir('figures'); end

%% PART A - Open and review the model files
% model3_sensitive_analysis.mod is model3.mod with phi read from parameters.mat;
% it is used for all of Part 2 (a: phi = 0.00 / 0.50 / 0.90, b+c: grid of phi).
% open model3_sensitive_analysis.mod

%% PART 2(a) - IRFs for three values of the habit parameter
COMPARE_HABIT_IRFs
exportgraphics(F_irf, fullfile('figures', 'part2a_irfs_phi.png'), 'Resolution', 300);


%% PART 2(b), 2(c) - Sensitivity analysis across phi
% The following block performs a parameter sweep over the habit parameter (phi),
% simulating the model for each value and collecting IRFs and steady-state values.

PHI = 0.00:0.01:0.95;            % grid for phi ("continuous" values)
XX  = nan(length(PHI), 6);       % IRF results: [C_peak C_init L_peak L_init I_peak I_init]
TT  = nan(length(PHI), 3);       % period of the peak response of C, L, I
Lmin = nan(length(PHI), 2);      % minimum of the labour IRF and its period
C_ss = nan(size(PHI));           % steady state of C
L_ss = nan(size(PHI));           % steady state of L
I_ss = nan(size(PHI));           % steady state of I

for i = 1:length(PHI)
    % 1. Save current phi value so that Dynare reads it in model3_sensitive_analysis.mod
    PHI_value = PHI(i);
    save('parameters.mat', 'PHI_value');

    % 2. Run the model for this specific phi
    dynare model3_sensitive_analysis.mod noclearall nolog;
    close all  % close figures created by Dynare

    % 3. Collect IRF statistics (in % deviations from steady state; loglinear option)
    irfC = oo_.irfs.C_e * 100;
    irfL = oo_.irfs.L_e * 100;
    irfI = oo_.irfs.I_e * 100;
    [XX(i,1), TT(i,1)] = max(irfC);  XX(i,2) = irfC(1);   % consumption: peak, impact
    [XX(i,3), TT(i,2)] = max(irfL);  XX(i,4) = irfL(1);   % labour:      peak, impact
    [Lmin(i,1), Lmin(i,2)] = min(irfL);                   % labour:      trough
    [XX(i,5), TT(i,3)] = max(irfI);  XX(i,6) = irfI(1);   % investment:  peak, impact

    % 4. Store steady-state values (loglinear option -> steady state is in logs)
    ss = exp(oo_.steady_state);
    C_ss(i) = ss(strcmp(M_.endo_names, 'C'));
    L_ss(i) = ss(strcmp(M_.endo_names, 'L'));
    I_ss(i) = ss(strcmp(M_.endo_names, 'I'));
end
delete('parameters.mat');

save('part2_results.mat', 'PHI', 'XX', 'TT', 'C_ss', 'L_ss', 'I_ss', 'Lmin', 'all_irfs', 'phi_values');


%% === Plot 1: Sensitivity of initial and peak IRFs to phi (Part 2b) ===
hb = gobjects(3,1);
F_b = figure('Color','w','Name','Part 2b: Sensitivity of IRFs to phi', 'Position',[100 100 750 850]);
tiledlayout(3,1,'Padding','compact','TileSpacing','compact');
panel_titles = {'Consumption ($C$)', 'Labour ($L$)', 'Investment ($I$)'};
for k = 1:3
    nexttile;
    hb(1) = plot(PHI, XX(:,2*k-1), '-',  'LineWidth', 1.6); hold on;
    hb(2) = plot(PHI, XX(:,2*k),   '--', 'LineWidth', 1.6);
    if k == 2   % labour: minimum of the IRF
        hb(3) = plot(PHI, Lmin(:,1), ':', 'LineWidth', 2.0, 'Color', [0.47 0.67 0.19]);
    end
    yline(0, ':k');
    xline(phi_values, ':', 'Color', [0.5 0.5 0.5]);   % calibrations used in Part 2a
    title(panel_titles{k}, 'Interpreter','latex');
    ylabel('\% deviation from SS', 'Interpreter','latex');
    grid on; box on;
end
xlabel('Habit formation parameter $\phi$', 'Interpreter','latex');
lgd = legend(hb, {'Peak (maximum) response','Initial response','Trough (minimum, $L$ only)'}, 'Interpreter','latex', ...
    'Orientation','horizontal', 'Box','off');
lgd.Layout.Tile = 'south';
sgtitle('Initial and peak responses to a 1\% TFP shock across $\phi$', 'Interpreter','latex');
exportgraphics(F_b, fullfile('figures', 'part2b_irf_sensitivity.png'), 'Resolution', 300);



%% === Plot 2: Steady states across phi, pairwise scatter plots (Part 2c) ===
pairs  = {C_ss, I_ss; C_ss, L_ss; L_ss, I_ss};
labels = {'$\bar{C}$', '$\bar{I}$'; '$\bar{C}$', '$\bar{L}$'; '$\bar{L}$', '$\bar{I}$'};
idx_mark = arrayfun(@(p) find(abs(PHI - p) == min(abs(PHI - p)), 1, 'first'), phi_values);

F_c = figure('Color','w','Name','Part 2c: Steady states across phi', 'Position',[100 100 1250 420]);
tl = tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
for k = 1:3
    nexttile; hold on;
    x = pairs{k,1}; y = pairs{k,2};
    plot(x, y, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.0);   % path as phi changes
    scatter(x, y, 30, PHI, 'filled');                              % grid points coloured by phi
    for m = 1:numel(idx_mark)                                      % highlight phi from Part 2a
        ii = idx_mark(m);
        scatter(x(ii), y(ii), 90, 'ko', 'LineWidth', 1.4);
        text(x(ii), y(ii), sprintf('  $\\phi=%.2f$', PHI(ii)), 'Interpreter','latex', ...
             'FontSize', 10, 'VerticalAlignment','top');
    end
    xlabel(labels{k,1}, 'Interpreter','latex', 'FontSize', 12);
    ylabel(labels{k,2}, 'Interpreter','latex', 'FontSize', 12);
    grid on; box on;
end
colormap(parula);
cb = colorbar; cb.Layout.Tile = 'east';
cb.Label.String = '$\phi$'; cb.Label.Interpreter = 'latex'; cb.Label.FontSize = 12;
title(tl, 'Steady states of consumption, labour and investment across $\phi$', 'Interpreter','latex');
exportgraphics(F_c, fullfile('figures', 'part2c_steady_states.png'), 'Resolution', 300);


%% === Numbers for the report ===
sel = unique([1, find(ismember(round(PHI*100), [25 50 75 80 85 90])), length(PHI)]);
fprintf('\n=== Part 2b: impact / peak responses (%%) and period of the peak ===\n');
fprintf('%5s | %7s %7s %3s | %7s %7s %3s %7s %3s | %7s %7s %3s\n', 'phi', ...
        'C_init','C_peak','t', 'L_init','L_peak','t','L_min','t', 'I_init','I_peak','t');
for i = sel
    fprintf('%5.2f | %7.3f %7.3f %3d | %7.3f %7.3f %3d %7.3f %3d | %7.3f %7.3f %3d\n', PHI(i), ...
        XX(i,2), XX(i,1), TT(i,1), XX(i,4), XX(i,3), TT(i,2), Lmin(i,1), Lmin(i,2), XX(i,6), XX(i,5), TT(i,3));
end
fprintf('\n=== Part 2c: steady states ===\n');
fprintf('%5s | %7s %7s %7s | %7s %7s\n', 'phi', 'C_ss', 'L_ss', 'I_ss', 'C/L', 'I/L');
for i = sel
    fprintf('%5.2f | %7.4f %7.4f %7.4f | %7.4f %7.4f\n', PHI(i), C_ss(i), L_ss(i), I_ss(i), ...
            C_ss(i)/L_ss(i), I_ss(i)/L_ss(i));
end
