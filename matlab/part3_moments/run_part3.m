%% PART 3 - Which of the models 2-6 best describes the data generating process?
% Structure follows run_.m and functions/Moments.m from seminar 06.
%   (a) models 2-6 extended with measurement equations for dy, dc, di, r  -> model*_ME.mod
%   (b) simulation of each model; variances, standard deviations and their ratios,
%       correlations and autocorrelations; comparison with DATA_DU.mat
%   (c) for every moment: which model is closest to the data
% Output: figures in ./figures (PNG), tables in ./tables (CSV), everything in part3_results.mat

%% PART 0 - Clean workspace and set Dynare path
clc; clear; close all;
cd(fileparts(mfilename('fullpath')));            % run from the folder of this script
if isempty(which('dynare'))
    addpath('C:\dynare\6.2\matlab')              % adjust to the local Dynare installation
end
addpath(genpath('functions'));
if ~isfolder('figures'), mkdir('figures'); end
if ~isfolder('tables'),  mkdir('tables');  end

%% PART 1 - Data
load('../DATA_DU.mat');                          % dy, dc, di, robs (decimal, robs demeaned)
DATA      = [dy dc di robs];
obsNames  = {'dy','dc','di','r'};
obsTitles = {'Output growth $\Delta y$', 'Consumption growth $\Delta c$', ...
             'Investment growth $\Delta i$', 'Interest rate $r$'};
T_data    = size(DATA,1);
nlags     = 5;
mD        = sim_moments(DATA, nlags);

%% PART 2 - Simulate models 2-6 (with measurement equations)
models      = {'model2_ME','model3_ME','model4_ME','model5_ME','model6_ME'};
modelShort  = {'M2','M3','M4','M5','M6'};
modelLabels = {'M2 basic','M3 habits','M4 non-Ricardian','M5 inv. adj. costs','M6 ISTC'};
nM = numel(models);

SIM = cell(nM,1);  mM = cell(nM,1);
for k = 1:nM
    dynare([models{k} '.mod'], 'noclearall', 'nolog');
    close all
    idx    = cellfun(@(v) find(strcmp(M_.endo_names, v)), obsNames);
    SIM{k} = oo_.endo_simul(idx, :)';            % simulated trajectories (periods in .mod)
    mM{k}  = sim_moments(SIM{k}, nlags);
end

%% PART 3 - Tables of moments (models vs data, as in Moments.m)
cols  = [modelShort, {'DATA'}];
pick  = @(f) [cell2mat(cellfun(@(m) m.(f)', mM, 'UniformOutput', false)'), mD.(f)'];

T_var = array2table(pick('var'), 'RowNames', obsNames, 'VariableNames', cols);
T_std = array2table(pick('std'), 'RowNames', obsNames, 'VariableNames', cols);
T_rel = array2table(pick('rel'), 'RowNames', obsNames, 'VariableNames', cols);

% correlations: all pairs of observables
[ii, jj]  = find(triu(true(4), 1));
pairNames = arrayfun(@(a,b) sprintf('corr(%s,%s)', obsNames{a}, obsNames{b}), ii, jj, 'UniformOutput', false);
CORR = zeros(numel(ii), nM+1);
for p = 1:numel(ii)
    for k = 1:nM, CORR(p,k) = mM{k}.corr(ii(p), jj(p)); end
    CORR(p,end) = mD.corr(ii(p), jj(p));
end
T_corr = array2table(CORR, 'RowNames', pairNames, 'VariableNames', cols);

% autocorrelations: lags 1..nlags of every observable
acfNames = reshape(arrayfun(@(l,j) sprintf('%s lag %d', obsNames{j}, l), ...
           repmat((1:nlags)', 1, 4), repmat(1:4, nlags, 1), 'UniformOutput', false), [], 1);
ACF = zeros(4*nlags, nM+1);
for k = 1:nM, ACF(:,k) = reshape(mM{k}.acf', [], 1); end
ACF(:,end) = reshape(mD.acf', [], 1);
T_acf = array2table(ACF, 'RowNames', acfNames, 'VariableNames', cols);

disp('=== Variances ===');                              disp(T_var)
disp('=== Standard deviations ===');                    disp(T_std)
disp('=== Standard deviations relative to dy ===');     disp(T_rel)
disp('=== Correlations ===');                           disp(T_corr)
disp('=== Autocorrelations ===');                       disp(T_acf)

%% PART 4 - Which model is closest to the data for each moment
% Moments compared: sd (4), sd relative to dy (3), correlations (6), autocorrelations lags 1-5 (20)
VEC = cell2mat(cellfun(@(m) m.vec, mM, 'UniformOutput', false));    % nM x nMoments
absDiff = abs(VEC - mD.vec);
[~, best] = min(absDiff, [], 1);
groups = {1:4, 5:7, 8:13, 14:numel(mD.vec)};
groupNames = {'sd','sd_rel_to_dy','correlations','autocorrelations'};

T_closest = table(mD.names', mD.vec', VEC(sub2ind(size(VEC), best, 1:numel(best)))', ...
    modelShort(best)', 'VariableNames', {'Moment','DATA','Closest_model_value','Closest_model'});
for k = 1:nM
    T_closest.(modelShort{k}) = VEC(k,:)';
end

COUNT = zeros(nM, numel(groups)+1);
for k = 1:nM
    for g = 1:numel(groups)
        COUNT(k,g) = sum(best(groups{g}) == k);
    end
    COUNT(k,end) = sum(best == k);
end
T_count = array2table(COUNT, 'RowNames', modelLabels, 'VariableNames', [groupNames, {'total'}]);

disp('=== Closest model for each moment ==='); disp(T_closest)
disp('=== Number of moments in which the model is closest to the data ==='); disp(T_count)

writetable(T_var,     fullfile('tables','variances.csv'),          'WriteRowNames', true);
writetable(T_std,     fullfile('tables','std.csv'),                'WriteRowNames', true);
writetable(T_rel,     fullfile('tables','relative_std.csv'),       'WriteRowNames', true);
writetable(T_corr,    fullfile('tables','correlations.csv'),       'WriteRowNames', true);
writetable(T_acf,     fullfile('tables','autocorrelations.csv'),   'WriteRowNames', true);
writetable(T_closest, fullfile('tables','closest_model.csv'));
writetable(T_count,   fullfile('tables','closest_model_count.csv'),'WriteRowNames', true);

save('part3_results.mat', 'DATA', 'SIM', 'mM', 'mD', 'T_var', 'T_std', 'T_rel', 'T_corr', ...
     'T_acf', 'T_closest', 'T_count', 'models', 'modelLabels');

%% PART 5 - Figures
colors = lines(nM);
mk     = {'o','s','^','d','v'};

% --- Figure 1: data vs. the first 200 simulated periods, one panel per variable and model ---
F1 = figure('Color','w','Name','Part 3: data vs simulated samples','Position',[50 50 1500 900]);
tiledlayout(4, nM, 'Padding','compact', 'TileSpacing','compact');
for j = 1:4
    yl = max(abs([DATA(:,j); reshape(cell2mat(cellfun(@(s) s(1:T_data,j), SIM, 'UniformOutput', false)), [], 1)]));
    for k = 1:nM
        nexttile; hold on; grid on; box on;
        plot(1:T_data, SIM{k}(1:T_data, j), 'Color', colors(k,:), 'LineWidth', 1.0);
        plot(1:T_data, DATA(:,j), 'k', 'LineWidth', 1.0);
        xlim([1 T_data]); ylim([-1 1]*yl*1.05);
        if j == 1, title(modelLabels{k}, 'Interpreter','none'); end
        if k == 1, ylabel(obsTitles{j}, 'Interpreter','latex'); end
        if j < 4, set(gca, 'XTickLabel', []); end
        if k > 1, set(gca, 'YTickLabel', []); end
    end
end
sgtitle('Observed data (black) and 200 simulated periods of each model (colour)', 'Interpreter','latex');
exportgraphics(F1, fullfile('figures','part3_data_vs_sim.png'), 'Resolution', 300);

% --- Figure 2: volatility, relative volatility and correlation with dy ---
F2 = figure('Color','w','Name','Part 3: volatility and comovement','Position',[100 100 1250 420]);
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
panelData = {pick('std'), pick('rel'), CORR(ii == 1, :)};
panelRows = {1:4, 2:4, 1:3};
ptitles   = {'Standard deviation', 'Std relative to $\Delta y$', 'Correlation with $\Delta y$'};
pticks    = {{'\Delta y','\Delta c','\Delta i','r'}, {'\Delta c/\Delta y','\Delta i/\Delta y','r/\Delta y'}, ...
             {'\Delta c','\Delta i','r'}};
for p = 1:3
    nexttile; hold on; grid on; box on;
    Mx = panelData{p}(panelRows{p}, :);
    b = bar(Mx, 'grouped', 'EdgeColor', 'none');
    for k = 1:nM, b(k).FaceColor = colors(k,:); end
    b(end).FaceColor = [0 0 0];
    set(gca, 'XTick', 1:numel(panelRows{p}), 'XTickLabel', pticks{p});
    title(ptitles{p}, 'Interpreter','latex');
end
lgd = legend([modelLabels, {'DATA'}], 'Orientation','horizontal', 'Box','off');
lgd.Layout.Tile = 'south';
sgtitle('Simulated moments of models 2--6 and moments of the data', 'Interpreter','latex');
exportgraphics(F2, fullfile('figures','part3_volatility_corr.png'), 'Resolution', 300);

% --- Figure 3: autocorrelations up to lag 5 (as in Moments.m) ---
F3 = figure('Color','w','Name','Part 3: autocorrelations','Position',[100 100 1100 750]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
for j = 1:4
    nexttile; hold on; grid on; box on;
    for k = 1:nM
        plot(1:nlags, mM{k}.acf(j,:), ['-' mk{k}], 'Color', colors(k,:), ...
             'MarkerFaceColor', colors(k,:), 'LineWidth', 1.3);
    end
    plot(1:nlags, mD.acf(j,:), '-kp', 'LineWidth', 2.2, 'MarkerSize', 10, 'MarkerFaceColor', 'y');
    yline(0, ':k', 'HandleVisibility', 'off');
    title(obsTitles{j}, 'Interpreter','latex'); xlabel('Lag'); xticks(1:nlags);
end
lgd = legend([modelLabels, {'DATA'}], 'Orientation','horizontal', 'Box','off');
lgd.Layout.Tile = 'south';
sgtitle('Autocorrelation functions: models vs. data', 'Interpreter','latex');
exportgraphics(F3, fullfile('figures','part3_autocorrelations.png'), 'Resolution', 300);
