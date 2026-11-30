// Model 3: Habits formation: U[C(t)-phi*C(t-1),O(t)]
// Dynare code
// File: model3_ME.mod  (model3.mod + measurement equations, Part 3)
// Jose L. Torres. University of Malaga (Spain)
// Endogenous variables
var dy, dc, di, r, Y, C, I, K, L, W, R, A;
// Exogenous variables
varexo e;
// Parameters
parameters alpha, beta, delta, gamma, rho, phi;
// Calibration
alpha = 0.35;
beta  = 0.97;
delta = 0.06;
gamma = 0.40;
rho   = 0.95;
phi   = 0.80;
// Equations of the model
model;
(gamma/(C-phi*C(-1))-beta*gamma*phi/(C(+1)-phi*C))
=(1-gamma)/((1-L)*(1-alpha)*Y/L);
(gamma/(C-phi*C(-1))-beta*gamma*phi/(C(+1)-phi*C))/
(gamma/(C(+1)-phi*C)-beta*gamma*phi/(C(+2)-phi*C(+1)))
=beta*(alpha*Y(+1)/K+(1-delta));
Y = A*(K(-1)^alpha)*(L^(1-alpha));
K = I+(1-delta)*K(-1);
I = Y-C;
W = (1-alpha)*A*(K(-1)^alpha)*(L^(-alpha));
R = alpha*A*(K(-1)^(alpha-1))*(L^(1-alpha));
log(A) = rho*log(A(-1))+ e;

// --- Measurement equations (seminar 06) ---
// Quarterly log growth rates (data: dy, dc, di)
dy = log(Y) - log(Y(-1));
dc = log(C) - log(C(-1));
di = log(I) - log(I(-1));
// Annualized log gross return on capital, G = R + 1 - delta (data: robs).
// The data are demeaned, so the steady-state value 4*log(1/beta) is subtracted
// (G = 1/beta in the steady state of every model 2-6).
r  = 4*log(R + 1 - delta) - 4*log(1/beta);
end;
// Initial values
initval;
Y = 1;
C = 0.8;
L = 0.3;
K = 3.5;
I = 0.2;
W = (1-alpha)*Y/L;
R = alpha*Y/K;
A = 1;
e = 0;
dy = 0; dc = 0; di = 0; r = 0;
end;
// Steady State
steady;
// Blanchard-Kahn conditions
check;
// Perturbation analysis
shocks;
var e; stderr 0.01;
end;
// Fixed seed so that the simulated series are replicable
set_dynare_seed(2026);
// Stochastic simulation: long simulated sample of the observables (first order)
// periods: length of the simulated sample
stoch_simul(order=1, periods=20000, irf=20, nograph, noprint) dy dc di r Y C I K L W R A;
