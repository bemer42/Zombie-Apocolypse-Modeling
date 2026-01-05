% Modeling the rates of the number of people who become zombies, 
% those who at risk of becoming zombies, and those few who are cured. 

clc
clear variables;
close all;

% Time Discretization:
t_0    = 0;
t_end  = 95; 
N_time = 1e5;
t_span = linspace(t_0,t_end,N_time);

% Define parameters:
alpha  = 0.2;    % zombificaiton rate
beta   = 0.1;     % zombie death rate  
gamma  = .3; 
par    = [alpha; beta; gamma];

% Define initial conditions:
Y_0 = [.9;.1;0];

% Implement ode solver:
dYdt = @(t,Y) RHS_SIR_Function(t,Y,par);
[t,Y_Solution] = ode23s(dYdt,t_span,Y_0);

% Define Solutions:
a = Y_Solution(:,1);
z = Y_Solution(:,2);
d = Y_Solution(:,3);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot Solution:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% figure(1)
% plot(t,a,'g-','linewidth',5)
% hold on
% plot(t,z,'r-','linewidth',5)
% plot(t,d,'b-','linewidth',5)
% title('Zombie Free','fontsize',35)
% xlabel('Time (t)','fontsize',30)
% ylabel('Population','fontsize',30)
% set(gca,'fontsize',25)
% legend('A(t)','Z(t)','D(t)')
% xlim([t_0 t_end])
% grid on
% grid minor

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot Solution:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
figure(1)
plot(t,a,'g-','linewidth',5)
hold on
plot(t,z,'r-','linewidth',5)
plot(t,d,'b-','linewidth',5)
title('Endemic','fontsize',35)
xlabel('Time (t)','fontsize',30)
ylabel('Population Density','fontsize',30)
set(gca,'fontsize',25)
legend('S(t)','I(t)','R(t)')
xlim([t_0 t_end])
grid on
grid minor

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stability analysis:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
J = @(A,Z,D) [-alpha*Z -alpha*A 0; alpha*Z alpha*A-beta 0; 0 beta 0];
%J1 = J(0,0,500)
J1 = J(0,0,0)
eig(J1)


