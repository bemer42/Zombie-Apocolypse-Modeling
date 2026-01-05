% Modeling the rates of the number of people who become zombies, 
% those who at risk of becoming zombies, and those few who are cured. 

clc
clear all;
close all;

% Time Discretization:
t_0    = 0;
t_end  = 250; 
N_time = 1e5;
t_span = linspace(t_0,t_end,N_time);

% Define parameters:
alpha = 0.2;
beta  = 0.1;
gamma = 0.05;
sigma = 0.04;

par = [alpha;beta;gamma;sigma];

% Define initial conditions:
Y_0 = [1;.01;0];

% Implement ode solver:
dYdt = @(t,Y) RHS_Improved_SIR_Function(t,Y,par);
[t,Y_Solution] = ode23s(dYdt,t_span,Y_0);

% Define Solutions:
a = Y_Solution(:,1);
z = Y_Solution(:,2);
d = Y_Solution(:,3);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot Solution:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
figure(2)
plot(t,a,'g-','linewidth',5)
hold on
plot(t,z,'r-','linewidth',5)
plot(t,d,'b-','linewidth',5)
title('Zombie Apocalypse + Resurrection','fontsize',35)
xlabel('Time (t)','fontsize',30)
ylabel('Population','fontsize',30)
set(gca,'fontsize',25)
legend('A(t)','Z(t)','D(t)')
xlim([t_0 t_end])
grid on
grid minor

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stability analysis:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
z_last = z(end);
J = @(A,Z,D) [-alpha*Z -alpha*A+sigma 0; alpha*Z alpha*A-beta-sigma gamma; 0 beta -gamma];
J1 = J(200,z_last,(beta*z_last)/sigma);
%J1 = J(500,0,0)
eig(J1)


