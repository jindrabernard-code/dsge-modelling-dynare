// Model 7: Taxes model (consumption, labour income and capital income taxes)
// Log-linearized version (Uhlig method), variables are log-deviations from steady state
// Dynare code
// File: model7_linear.mod
// Based on: Jose L. Torres, Introduction to Dynamic Macroeconomic General Equilibrium Models, ch. 7
//
// Timing: Dynare uses the end-of-period capital convention, so K in this file
// is the capital stock chosen in t (K_{t+1} in the derivation) and K(-1)
// is the stock available for production in t (K_t in the derivation).

// Endogenous variables (hat = log-deviation from steady state)
var Y, C, I, K, L, W, R, G, A;
// Exogenous variables
varexo e;
// Parameters
parameters alpha, beta, delta, gamma, rho, tauc, taul, tauk;
// Calibration (Torres, Table 7.2 and model7a.mod; taxes = Spain 2005, Bosca et al. 2009)
// Note: Table 7.2 lists gamma = 0.45, but Torres' own model7a.mod and models 2-6 use 0.40;
// 0.40 is kept so the model is comparable with models 2-6.
alpha = 0.35;
beta  = 0.97;
delta = 0.06;
gamma = 0.40;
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
end;

// Steady state (all log-deviations equal zero)
steady;
// Blanchard-Kahn conditions
check;
// Shock analysis: TFP shock of 1 %
shocks;
var e; stderr 0.01;
end;
// Stochastic simulation
stoch_simul(order=1, irf=40);
