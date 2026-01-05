% Modeling the rates of the number of people who become zimbies, 
% those who at risk of becoming zombies, and those few who are cured. 

% S=Sucesptibles=those who can catch the disease
% Z=Zombies
% C=Cured

clear all;
close all;

%Parameters
N = 303824640; %total population
B = 0.94514; %Beta, incidence rates
a = 0.0467; %alpha, birth rates
y = 0.38873; %gamma,recovery rates

% Note: Once a person is infected they are considered dead, which is why for my
% system of equations, I do not include mu, which represents the death rate.
% But in this case, gamma. the incident rate, will present the death rate.

%Time Discrenation
T      = 1e5;
t_0    = 0;
t_end  = 24; 
t_span = linspace(t_0,t_end,T);

% Right hand sides of the system %dSdt represents the rate of people who are 
% at risk of catching the diease. Everyone is at risk, hence why the birth 
% rates is multiplied by the population, N. After that, the number of births 
% is multiplied by S times the number of zombies divided by the population. 
% This represents the number of people who are still at risk of getting the 
% disease in addtion to those who were zombies (even if they are cured, they 
% still have a chance of getting the disease again. 

dSdt = @(t,S,Z,C) (a*N)+(B*S*(Z/N))+(B*S*(C/N));

%Dzdt represents the rate of people who become zombies: I multiplied the number of births by the numher of those who are at
%risk of catching the disease minus those who are zobies.S is added because as the number of zombies increase, the more at risk people are of becoming zombies. 

dZdt= @ (t,S,Z,C) ((B*S*Z)/(N))-(y*Z)+S; %u*Z;(S/N)+(y*Z)

%dC/dt represents the rate of people who are cured from the diease. For this function, I subtract the number of zombies from those who are cured from the diease. 

dCdt= @ (t,S,Z,C)(y*Z)-(y*(C/N));

%Initial conditions
S_0 = .5*N;
Z_0 = .5*N;
C_0 = 0;

% This creates a vector function, denoted A, for the right hand side
dAdt = @(t,A) [dSdt(t,A(1),A(2),A(3));
               dZdt(t,A(1),A(2),A(3));
               dCdt(t,A(1),A(2),A(3))];
                
A_0 = [S_0,Z_0, C_0]; 

% Implement solver
[t,A] = ode15s(dAdt,t_span,A_0); %ode solves the differential equation

% Splitting the matrix A

S = A(:,1);
Z = A(:,2); 
C = A(:,3); 

% Plotting of the rates dS/dt,dZ/dt,dC/dt
figure(1)
plot(t,S,'b','linewidth',3)
hold on
plot(t,Z,'r','linewidth',3)
hold on
plot(t,C,'g','linewidth',3)
grid on
legend('Sucesptibles','Zombies','Cured')
title('Zombie Apocalypse','fontsize',25)
xlabel('Time (hours)','fontsize',15)
ylabel('Population','fontsize',15)

                   