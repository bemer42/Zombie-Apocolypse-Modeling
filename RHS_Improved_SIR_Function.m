function dYdt = RHS_Improved_SIR_Function(t,Y,par)

% Define variables:
a = Y(1);
z = Y(2);
d = Y(3);

% Define parameters:
alpha = par(1);
beta  = par(2);
gamma = par(3);
sigma = par(4);

% Define equations:
dadt = -alpha*sqrt(z)*a + sigma*z;
dzdt = alpha*sqrt(z)*a - beta*z + gamma*d - sigma*z;
dddt = beta*z - gamma*d;

% Assemble equations into a single column vector:
dYdt = [dadt; dzdt; dddt];

end