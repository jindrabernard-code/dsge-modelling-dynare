// Model 4: Ricardian and non-Ricardian agents
// Dynare code
// File: model4_ME.mod  (model4.mod + measurement equations, Part 3)
// Jose L. Torres. University of Malaga (Spain)
// Endogenous variables
var dy, dc, di, r, Y, C, C1, C2, I, I1, K, K1, L, L1, L2, W, R, A;
// Exogenous variables
varexo e;
// Parameters
parameters alpha, beta, delta, gamma, omega, rho;
// Calibration of the parameters
alpha = 0.35;
beta  = 0.97;
delta = 0.06;
gamma = 0.40;
omega = 0.50;
rho   = 0.95;
// Equations of the model economy
model;
C1=(gamma/(1-gamma))*(1-L1)*W;
C2=(gamma/(1-gamma))*(1-L2)*W;
C2=W*L2;
C =omega*C1+(1-omega)*C2;
1 = beta*((C1/C1(+1))
*(R(+1)+(1-delta)));
K = omega*K1;
L = omega*L1+(1-omega)*L2;
Y = A*(K(-1)^alpha)*(L^(1-alpha));
K1= I1+(1-delta)*K1(-1);
I1= W*L1+R*K1-C1;
I = omega*I1;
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
C1= 0.6;
C2= 0.2;
L = 0.3;
L1= 0.3;
L2= 0.3;
K = 3.5;
K1= 4;
I = 0.2;
I1= 0.3;
W = (1-alpha)*Y/L;
R = alpha*Y/K;
A = 1;
e = 0;
dy = 0; dc = 0; di = 0; r = 0;
end;
// Steady state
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
