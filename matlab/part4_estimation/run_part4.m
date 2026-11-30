%% PART 4 - Bayesian estimation of model 7 (Taxes model) on DATA_DU.mat
% Structure follows run_.m (seminar 07) and run_estimation_Lubik.m (seminar 09).
%   (a) observed variables dy, di; measurement equations (+ measurement error of di)
%   (b) estimated parameters alpha, rho, std(e), std(e_di); gamma calibrated (Lss ~ 1/3); priors in the .mod file
%   (c) posterior mode (mode_compute=6), RWMH with 2 chains, convergence diagnostics,
%       priors vs posteriors
%   (d) Bayesian IRFs of output, consumption, labour and investment
% Output: figures in ./figures (PNG), tables in ./tables (CSV), everything in part4_results.mat

%% PART 0 - Clean workspace and set Dynare path
clc; clear; close all;
cd(fileparts(mfilename('fullpath')));            % run from the folder of this script
if isempty(which('dynare'))
    addpath('C:\dynare\6.2\matlab')              % adjust to the local Dynare installation
end
if ~isfolder('figures'), mkdir('figures'); end
if ~isfolder('tables'),  mkdir('tables');  end

%% PART 1 - Data for the estimation
% DATA_DU.mat: quarterly growth rates (decimal) and demeaned annualized interest rate
load('../DATA_DU.mat');                          % dy, dc, di, robs
T = numel(dy);

% the model has no trend, so the steady state of dy and di is zero
fprintf('Sample means: dy = %.5f, di = %.5f\n', mean(dy), mean(di));
assert(all(isfinite([dy di]), 'all'), 'The dataset contains missing or nonfinite observations.');

% only the observed variables enter the data file for Dynare
save('data_estimation.mat', 'dy', 'di');

F0 = figure('Color','w','Name','Part 4: observed data','Position',[100 100 1000 380]);
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
obs   = {dy, di};
otit  = {'Output growth $\Delta y$', 'Investment growth $\Delta i$'};
for j = 1:2
    nexttile; hold on; grid on; box on;
    plot(1:T, obs{j}, 'k', 'LineWidth', 1.0);
    yline(0, ':k');
    xlim([1 T]); xlabel('Quarter');
    title(otit{j}, 'Interpreter','latex');
end
sgtitle('Observed variables used in the estimation (DATA\_DU.mat)', 'Interpreter','latex');
exportgraphics(F0, fullfile('figures','part4_data.png'), 'Resolution', 300);

%% PART 2 - Estimation
dynare model7_linear_ME.mod noclearall

%% PART 3 - Tables: priors and posteriors
names = bayestopt_.name(:);                       % order used by Dynare: shock std first, then parameters
isSE  = startsWith(names, 'stderr ');
names = regexprep(names, '^stderr ', '');
pref  = repmat({'parameters'}, numel(names), 1);  pref(isSE) = {'shocks_std'};
pn    = names;  pn(isSE) = strcat('SE_', names(isSE));
fld   = @(s, i) s.(pref{i}).(names{i});

np = numel(pn);
prior_shape = {'beta','gamma','normal','inv_gamma','uniform','inv_gamma2','','weibull'};
TAB = zeros(np, 7);  shp = cell(np,1);
for i = 1:np
    TAB(i,:) = [bayestopt_.p1(i), bayestopt_.p2(i), fld(oo_.posterior_mode, i), ...
                fld(oo_.posterior_mean, i), fld(oo_.posterior_hpdinf, i), ...
                fld(oo_.posterior_hpdsup, i), fld(oo_.posterior_std, i)];
    shp{i} = prior_shape{bayestopt_.pshape(i)};
end
T_est = array2table(TAB, 'RowNames', pn, 'VariableNames', ...
    {'prior_mean','prior_std','post_mode','post_mean','HPD_inf_90','HPD_sup_90','post_std'});
T_est.prior = shp;
T_est.std_ratio = T_est.post_std ./ T_est.prior_std;    % posterior std / prior std
disp('=== Priors and posteriors ==='); disp(T_est)
writetable(T_est, fullfile('tables','estimation_results.csv'), 'WriteRowNames', true);

% acceptance rates of the chains
mhdir = fullfile(M_.dname, 'metropolis');
h = load(fullfile(mhdir, [M_.fname '_mh_history_0.mat']));
acc = h.record.AcceptanceRatio(:);
T_acc = table((1:numel(acc))', acc*100, repmat(options_.mh_replic, numel(acc), 1), ...
    repmat(floor(options_.mh_replic*(1-options_.mh_drop)), numel(acc), 1), ...
    'VariableNames', {'chain','acceptance_pct','draws','kept_draws'});
disp('=== Metropolis-Hastings chains ==='); disp(T_acc)
writetable(T_acc, fullfile('tables','mh_acceptance.csv'));

%% PART 4 - Figures produced by Dynare (mode check, convergence, priors vs posteriors)
gdir = fullfile(M_.dname, 'graphs');
dynFigs = {[M_.fname '_CheckPlots1'],         'part4_mode_check';
           [M_.fname '_udiag1'],              'part4_convergence_univariate_1';
           [M_.fname '_udiag2'],              'part4_convergence_univariate_2';
           [M_.fname '_mdiag'],               'part4_convergence_multivariate'};
for f = 1:size(dynFigs,1)
    src = fullfile(gdir, [dynFigs{f,1} '.fig']);
    if isfile(src)
        hf = openfig(src, 'invisible');
        set(hf, 'Color', 'w');
        exportgraphics(hf, fullfile('figures', [dynFigs{f,2} '.png']), 'Resolution', 300);
        close(hf);
    end
end

% priors (grey) and posteriors (black), posterior mode (dashed)
F3 = figure('Color','w','Name','Part 4: priors and posteriors','Position',[100 100 1100 600]);
tiledlayout(2, 3, 'Padding','compact','TileSpacing','compact');
for i = 1:np
    nexttile; hold on; grid on; box on;
    [xp, fp] = draw_prior_density(i, bayestopt_);
    pd = fld(oo_.posterior_density, i);
    hp = plot(xp, fp, 'Color', [0.6 0.6 0.6], 'LineWidth', 2);
    hq = plot(pd(:,1), pd(:,2), 'k', 'LineWidth', 2);
    hm = xline(TAB(i,3), '--', 'Color', [0 0.6 0], 'LineWidth', 1.5);
    if isSE(i)
        xlim([0 3*max(pd(:,1))]);
    else
        xlim([min([xp(:); pd(:,1)]) max([xp(:); pd(:,1)])]);
    end
    ylim([0 inf]);
    title(strrep(pn{i}, '_', '\_'));
end
lgd = legend([hp hq hm], {'prior', 'posterior', 'posterior mode'}, 'Box','off', 'FontSize', 11);
lgd.Layout.Tile = np + 1;
sgtitle('Prior and posterior distributions', 'Interpreter','latex');
exportgraphics(F3, fullfile('figures','part4_priors_posteriors.png'), 'Resolution', 300);

% trace plots of both chains (draws after burn-in)
draws = cell(numel(acc), 1);
for b = 1:numel(acc)
    files = dir(fullfile(mhdir, sprintf('%s_mh*_blck%d.mat', M_.fname, b)));
    [~, o] = sort(cellfun(@(s) sscanf(regexprep(s, '.*_mh(\d+)_blck.*', '$1'), '%d'), {files.name}));
    X = [];
    for f = o
        d = load(fullfile(mhdir, files(f).name), 'x2');
        X = [X; d.x2];                                                   %#ok<AGROW>
    end
    draws{b} = X(floor(options_.mh_drop*size(X,1))+1:end, :);
end
F1 = figure('Color','w','Name','Part 4: MCMC traces','Position',[100 100 1100 650]);
tiledlayout(ceil(np/2), 2, 'Padding','compact','TileSpacing','compact');
cc = lines(numel(acc));
for i = 1:np
    nexttile; hold on; grid on; box on;
    for b = 1:numel(acc)
        plot(draws{b}(:,i), 'Color', [cc(b,:) 0.6], 'LineWidth', 0.5);
    end
    yline(TAB(i,4), 'k', 'LineWidth', 1.2);
    title(strrep(pn{i}, '_', '\_'));
    xlim([1 size(draws{1},1)]);
end
lgd = legend([arrayfun(@(b) sprintf('chain %d', b), 1:numel(acc), 'UniformOutput', false), {'posterior mean'}], ...
             'Orientation','horizontal', 'Box','off');
lgd.Layout.Tile = 'south';
sgtitle('Metropolis--Hastings draws after burn-in', 'Interpreter','latex');
exportgraphics(F1, fullfile('figures','part4_traces.png'), 'Resolution', 300);

%% PART 5 - Bayesian IRFs of output, consumption, labour and investment
irfVars   = {'Y','C','L','I'};
irfTitles = {'Output ($Y$)', 'Consumption ($C$)', 'Labour ($L$)', 'Investment ($I$)'};
H = options_.irf;
IRF = struct();
F2 = figure('Color','w','Name','Part 4: Bayesian IRFs','Position',[100 100 1000 650],'Renderer','painters');
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
for v = 1:numel(irfVars)
    fn = [irfVars{v} '_e'];
    m  = oo_.PosteriorIRF.dsge.Mean.(fn)(:)   * 100;          % % deviation from SS
    lo = oo_.PosteriorIRF.dsge.HPDinf.(fn)(:) * 100;
    hi = oo_.PosteriorIRF.dsge.HPDsup.(fn)(:) * 100;
    IRF.(irfVars{v}) = [m lo hi];
    nexttile; hold on; grid on; box on;
    fill([1:H, H:-1:1], [lo' fliplr(hi')], [0.75 0.75 0.75], 'EdgeColor','none');
    plot(1:H, m, 'k', 'LineWidth', 1.8);
    plot([1 H], [0 0], ':k', 'HandleVisibility', 'off');
    xlim([1 H]); xlabel('Quarter');
    if mod(v,2) == 1, ylabel('\% deviation from SS', 'Interpreter','latex'); end
    title(irfTitles{v}, 'Interpreter','latex');
end
lgd = legend({'90\% HPD interval', 'posterior mean'}, 'Interpreter','latex', ...
             'Orientation','horizontal', 'Box','off');
lgd.Layout.Tile = 'south';
sgtitle('Bayesian impulse responses to a technology shock of one posterior standard deviation', ...
        'Interpreter','latex');
exportgraphics(F2, fullfile('figures','part4_bayesian_irfs.png'), 'Resolution', 300);

fprintf('\n=== Bayesian IRFs (posterior mean, %% deviation from SS) ===\n');
fprintf('%-4s | %8s %8s %6s | %8s %8s\n', 'var', 'impact', 'peak', 'tPeak', 't=10', 't=40');
for v = 1:numel(irfVars)
    x = IRF.(irfVars{v})(:,1);
    [pk, tpk] = max(abs(x));
    fprintf('%-4s | %8.4f %8.4f %6d | %8.4f %8.4f\n', irfVars{v}, x(1), sign(x(tpk))*pk, tpk, x(10), x(H));
end

save('part4_results.mat', 'T_est', 'T_acc', 'IRF', 'draws', 'pn');
