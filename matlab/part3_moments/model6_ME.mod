// Model 6: Investment Specific Technological Change
// K(t+1)=(1-delta)*K(t)+Z(t)*I(t)
// Dynare code
// File: model6_ME.mod  (model6.mod + measurement equations, Part 3)
// Jose L. Torres. University of Malaga (Spain)
// Endogenous variables
var dy, dc, di, r, Y, C, I, K, L, W, R, A, Z;
// Exogenous variables
varexo e, u;
// Parameters
parameters alpha, beta, delta, gamma, rho1, rho2;
// Calibration of the parameters
alpha = 0.35;
beta = 0.97;
delta = 0.06;
gamma = 0.40;
rho1 = 0.95;
rho2 = 0.95;
// Equations of the model economy
model;
C = (gamma/(1-gamma))*(1-L)*(1-alpha)*Y/L;
1 = beta*(Z*C/(Z(+1)*C(+1)))
*(Z*alpha*Y(+1)/K+(1-delta));
Y = A*(K(-1)^alpha)*(L^(1-alpha));
K = Z*I+(1-delta)*K(-1);
I = Y-C;
W = (1-alpha)*A*(K(-1)^alpha)*(L^(-alpha));
R = alpha*A*(K(-1)^(alpha-1))*(L^(1-alpha));
log(A) = rho1*log(A(-1))+e;
log(Z) = rho2*log(Z(-1))+u;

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
Z = 1;
e = 0;
u = 0;
dy = 0; dc = 0; di = 0; r = 0;
end;
// Steady state
steady;
// Blanchard-Kahn conditions
check;
// Perturbation analysis
shocks;
var e; stderr 0.01;
var u; stderr 0.01;
end;
// Fixed seed so that the simulated series are replicable
set_dynare_seed(2026);
// Stochastic simulation: long simulated sample of the observables (first order)
// periods: length of the simulated sample
stoch_simul(order=1, periods=20000, irf=20, nograph, noprint) dy dc di r Y C I K L W R A;
