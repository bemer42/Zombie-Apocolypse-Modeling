function dYdt = RHS_SIR_Function(t,Y,par)

% Define variables:
a = Y(1);
z = Y(2);
d = Y(3);

% Define parameters:
alpha = par(1);
beta  = par(2);
gamma = par(3);

% Define equations:
dadt = -alpha*z*a + gamma*d;
dzdt = alpha*z*a - beta*z;
dddt = beta*z - gamma*d;

% Assemble equations into a single column vector:
dYdt = [dadt; dzdt; dddt];

end