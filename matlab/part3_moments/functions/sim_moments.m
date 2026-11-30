function m = sim_moments(X, nlags)
% SIM_MOMENTS  Second moments of the observables [dy dc di r] (based on Moments.m, seminar 06)
%   m = sim_moments(X, nlags)
%   X     ... T x 4 matrix of the series in the order dy, dc, di, r
%   nlags ... number of autocorrelation lags (default 5)
%
%   m.var   1x4  variances
%   m.std   1x4  standard deviations
%   m.rel   1x4  standard deviations relative to dy (std(x)/std(dy))
%   m.corr  4x4  correlation matrix
%   m.acf   4xnlags autocorrelations (lags 1..nlags), computed with acf.m
%   m.vec   vector of the moments compared with the data:
%           [std (4), std/std(dy) (3), correlations (6 pairs), acf lags 1..nlags (4*nlags)]
%   m.names names of the elements of m.vec
if nargin < 2, nlags = 5; end
v = {'dy','dc','di','r'};

m.var  = var(X);
m.std  = std(X);
m.rel  = m.std ./ m.std(1);
m.corr = corr(X);
m.acf  = zeros(size(X,2), nlags);
for j = 1:size(X,2)
    m.acf(j,:) = acf(X(:,j), nlags)';
end

[ii, jj] = find(triu(true(4), 1));
corrPairs = m.corr(sub2ind([4 4], ii, jj))';
acfVec    = reshape(m.acf', 1, []);
m.vec = [m.std, m.rel(2:4), corrPairs, acfVec];

m.names = [strcat('sd(', v, ')'), strcat('sd(', v(2:4), ')/sd(dy)'), ...
           arrayfun(@(a,b) sprintf('corr(%s,%s)', v{a}, v{b}), ii', jj', 'UniformOutput', false), ...
           reshape(arrayfun(@(l,j) sprintf('acf%d(%s)', l, v{j}), ...
                   repmat((1:nlags)', 1, 4), repmat(1:4, nlags, 1), 'UniformOutput', false), 1, [])];
end
