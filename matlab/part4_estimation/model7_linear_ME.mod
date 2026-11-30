// Model 7: Taxes model - Bayesian estimation (Part 4 of the assignment)
// Log-linearized version of model7_linear.mod extended with measurement equations
// Dynare code
// File: model7_linear_ME.mod
// Based on: Jose L. Torres, Introduction to Dynamic Macroeconomic General Equilibrium Models, ch. 7
// Estimation set-up follows model4_linear_ME_solution.mod (seminar 07)
//
// Timing: Dynare uses the end-of-period capital convention, so K in this file
// is the capital stock chosen in t (K_{t+1} in the derivation) and K(-1)
// is the stock available for production in t (K_t in the derivation).

// Endogenous variables (hat = log-deviation from steady state)
// dy, di: measurement variables (quarterly growth rates of output and investment)
var Y, C, I, K, L, W, R, G, A, dy, di;
// Exogenous variables
// e:    technology innovation (structural shock)
// e_di: measurement error of investment growth
varexo e, e_di;
// Parameters
parameters alpha, beta, delta, gamma, rho, tauc, taul, tauk;
// Initial calibration (Torres, Table 7.2 and model7a.mod; taxes = Spain 2005, Bosca et al. 2009)
// alpha and rho are estimated below; these values are only the starting point
alpha = 0.35;
beta  = 0.97;
delta = 0.06;
// gamma is calibrated, not estimated: in the log-linear model it only sets Lss, and without
// data on hours its effect cannot be separated from std(e). gamma = 0.50 gives Lss ~ 1/3
// (one third of time spent working; Kydland and Prescott 1982, Cooley and Prescott 1995)
// at the tax rates below (Lss = 0.327 at alpha = 0.35, 0.336 at alpha = 0.27).
gamma = 0.50;
rho   = 0.95;
tauc  = 0.116;   // consumption tax
taul  = 0.348;   // labour income tax
tauk  = 0.225;   // capital income tax (on net return R - delta)

// Equations of the model
model(linear);
// --- Steady-state ratios (model-local variables, recomputed whenever parameters change) ---
// Euler equation in SS:      R = delta + (1/beta - 1)/(1 - tauk)
# Rss  = delta + (1/beta - 1)/(1 - tauk);
// Marginal product of capital: K/L = (alpha*A/R)^(1/(1-alpha)), A_ss = 1
# KL   = (alpha/Rss)^(1/(1-alpha));
# YL   = KL^alpha;
# IL   = delta*KL;
# CL   = YL - IL;
# Wss  = (1-alpha)*YL;
// Intratemporal condition solved for L: 1 - L = phi*L
# phi  = ((1-gamma)/gamma)*(CL/Wss)*((1+tauc)/(1-taul));
# Lss  = 1/(1+phi);
# Kss  = KL*Lss;
# Yss  = YL*Lss;
# Iss  = IL*Lss;
# Css  = CL*Lss;
# Gss  = tauc*Css + taul*Wss*Lss + tauk*(Rss-delta)*Kss;

// 1) Intratemporal condition (labour supply)
W = C + (Lss/(1-Lss))*L;
// 2) Intertemporal Euler equation
C(+1) - C = beta*(1-tauk)*Rss*R(+1);
// 3) Marginal product of capital
R = Y - K(-1);
// 4) Marginal product of labour
W = Y - L;
// 5) Cobb-Douglas production function
Y = A + alpha*K(-1) + (1-alpha)*L;
// 6) Capital accumulation
K = (1-delta)*K(-1) + delta*I;
// 7) Aggregate resource constraint
Y = (Css/Yss)*C + (Iss/Yss)*I;
// 8) Government budget constraint (lump-sum transfers G), eq. (7.23);
//    taxed capital income is (R - delta)*K_t, i.e. K(-1) in Dynare timing
G = (tauc*Css/Gss)*C + (taul*Wss*Lss/Gss)*(W + L)
  + (tauk*(Rss-delta)*Kss/Gss)*K(-1) + (tauk*Rss*Kss/Gss)*R;
// 9) Technology process
A = rho*A(-1) + e;

// --- Measurement equations (seminar 06/07) ---
// Growth rates are first differences of log-deviations: dy = log(Y) - log(Y(-1))
// 10) Output growth (observed without measurement error)
dy = Y - Y(-1);
// 11) Investment growth with measurement error e_di
di = I - I(-1) + e_di;
end;

// Steady state (all log-deviations equal zero)
steady;
// Blanchard-Kahn conditions
check;

// Shock calibration (starting values; both standard deviations are estimated)
shocks;
var e;    stderr 0.01;
var e_di; stderr 0.01;
end;

// Observed variables: series dy and di in data_estimation.mat (prepared by run_part4.m)
varobs dy, di;

// Estimated parameters: name, prior distribution, prior mean, prior standard deviation
// beta, delta, gamma and the tax rates stay calibrated
estimated_params;
    alpha,       BETA_PDF,      0.35, 0.05;
    rho,         BETA_PDF,      0.80, 0.10;
    stderr e,    INV_GAMMA_PDF, 0.01, 2;
    stderr e_di, INV_GAMMA_PDF, 0.01, 2;
end;

// Fixed seed so that the MCMC draws are replicable
set_dynare_seed(2026);

// mode_compute=6: Monte-Carlo based optimisation routine (as in seminar 07)
// mode_check:    plots of the log posterior around the computed mode
// mh_replic:     Metropolis-Hastings draws per chain
// mh_nblocks:    number of chains
// mh_jscale:     scale of the proposal distribution
// mh_drop:       fraction of each chain discarded as burn-in
// bayesian_irf, irf=40: posterior IRFs over 40 periods
// graph_format=(fig): figures saved as .fig, exported to PNG by run_part4.m
estimation(
    datafile   = data_estimation,
    mode_compute = 6,
    mode_check,
    mh_replic  = 200000,
    mh_nblocks = 2,
    mh_jscale  = 0.5,
    mh_drop    = 0.4,
    bayesian_irf,
    irf        = 40,
    graph_format = (fig)
) Y C L I K W R A dy di;
