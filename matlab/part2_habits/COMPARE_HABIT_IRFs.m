% COMPARE_HABIT_IRFs.m
% Part 2(a): IRFs to a 1% TFP shock for three values of the habit parameter phi
% (based on COMPARE_TECHNOLOGY_IRFs2.m from seminar 05)
% Executable in MATLAB with Dynare in the path; called from run_part2.m

% Values of phi to compare; the model is model3_sensitive_analysis.mod,
% which reads phi from parameters.mat (same mechanism as in Parts 2b, 2c)
phi_values  = [0.00, 0.50, 0.90];
model_names = arrayfun(@(k) sprintf('phi%d', k), 1:numel(phi_values), 'UniformOutput', false);

% List of endogenous variables to be plotted
endo_vars  = {'Y', 'C', 'I', 'K', 'L', 'W', 'R', 'A'};
var_titles = {'Output ($Y$)', 'Consumption ($C$)', 'Investment ($I$)', ...
              'Capital ($K$)', 'Labour ($L$)', 'Wage ($W$)', ...
              'Rental rate of capital ($R$)', 'Technology ($A$)'};

% Line styles and colors for the three calibrations
colors = lines(length(model_names));
styles = {'-', '--', '-.'};

% Output structure to store IRFs (in % deviations from steady state)
all_irfs = struct();

for i = 1:length(model_names)
    model = model_names{i};
    PHI_value = phi_values(i);
    save('parameters.mat', 'PHI_value');
    dynare model3_sensitive_analysis.mod noclearall nolog;
    close all  % close figures created by Dynare

    % Save IRFs from oo_.irfs into the structure
    % (stoch_simul uses the loglinear option, so IRFs are log-deviations -> x100 = %)
    for v = 1:length(endo_vars)
        varname = endo_vars{v};
        field = [varname, '_e'];  % response of the variable to the technology shock e
        if isfield(oo_.irfs, field)
            all_irfs.(model).(varname) = oo_.irfs.(field)' * 100;
        else
            warning('The result %s is missing %s', model, field);
            all_irfs.(model).(varname) = nan(40, 1);
        end
    end
end

% --- Plotting the IRFs ---
lag = 1:40;
F_irf = figure('Color','w', 'Name','Part 2a: IRFs to TFP shock for different phi', ...
               'NumberTitle','off', 'Position',[100 100 1100 800]);
tiledlayout(3,3,'Padding','compact','TileSpacing','compact');
for v = 1:length(endo_vars)
    nexttile; hold on; grid on; box on;
    for i = 1:length(model_names)
        model = model_names{i};
        plot(lag, all_irfs.(model).(endo_vars{v}), styles{i}, ...
             'LineWidth', 1.8, 'Color', colors(i,:));
    end
    yline(0, ':k');
    xlim([1 40]);
    title(var_titles{v}, 'Interpreter','latex');
    if mod(v,3) == 1
        ylabel('\% deviation from SS', 'Interpreter','latex');
    end
end
% --- Tile 9: legend only ---
nexttile; axis off; hold on;
h = gobjects(length(model_names),1);
for i = 1:length(model_names)
    h(i) = plot(NaN, NaN, styles{i}, 'LineWidth', 1.8, 'Color', colors(i,:));
end
legend(h, arrayfun(@(p) sprintf('habit parameter $\\phi = %.2f$', p), phi_values, ...
       'UniformOutput', false), 'Interpreter','latex', 'Location','west', 'Box','off', 'FontSize',11);
sgtitle('Impulse responses to a 1\% TFP shock (model 3, habit formation)', 'Interpreter','latex');

% --- Table of key numbers for the comment in the report ---
fprintf('\n=== Part 2a: IRFs to a 1%% TFP shock (in %% deviation from SS) ===\n');
fprintf('%-4s %6s | %8s %8s %6s | %8s %8s\n', 'var', 'phi', 'impact', 'peak', 'tPeak', 't=10', 't=40');
for v = 1:length(endo_vars)
    for i = 1:length(model_names)
        x = all_irfs.(model_names{i}).(endo_vars{v});
        [pk, tpk] = max(x);
        fprintf('%-4s %6.2f | %8.4f %8.4f %6d | %8.4f %8.4f\n', endo_vars{v}, phi_values(i), ...
                x(1), pk, tpk, x(10), x(40));
    end
end
