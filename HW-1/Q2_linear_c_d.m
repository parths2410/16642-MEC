clc;
clear;
close all;

A = [0, 0, 1, 0;
     0, 0, 0, 1;
     0, 1, -3, 0;
     0, 2, -3, 0];

B = [0;
    0;
    1;
    1];
 
% c) compute eigenvalues of A and talk about stability
eigA = eig(A)

% d) Use LQR to find K, use ode45 to solve eq and plot the state
Q = [1, 0, 0, 0;
     0, 5, 0, 0;
     0, 0, 1, 0;
     0, 0, 0, 5];
R = 10;

K = lqr(A, B, Q, R);

t_final = 30;
dt = 0.01;
tspan = 0:dt:t_final;

x_0 = [0; 0.1; 0; 0];
[t, x] = ode45(@(t_x, x) (A - B*K)*x, tspan, x_0);
figure;
plot(t, x);
grid on;
grid minor
hl = legend('$x_c$','$\dot{x_c}$','$\phi$','$\dot{\phi}$');
set(hl, 'Interpreter', 'latex');
title('State vs Time')
xlabel('Time (seconds)')
ylabel('State')

x_0 = [0; 0.5; 0; 0];
[t, x] = ode45(@(t_x, x) (A - B*K)*x, tspan, x_0);
figure;
plot(t, x);
grid on;
grid minor
hl = legend('$x_c$','$\dot{x_c}$','$\phi$','$\dot{\phi}$');
set(hl, 'Interpreter', 'latex');
title('State vs Time')
xlabel('Time (seconds)')
ylabel('State')

x_0 = [0; 1.0886; 0; 0];
[t, x] = ode45(@(t_x, x) (A - B*K)*x, tspan, x_0);
figure;
plot(t, x);
grid on;
grid minor
hl = legend('$x_c$','$\dot{x_c}$','$\phi$','$\dot{\phi}$');
set(hl, 'Interpreter', 'latex');
title('State vs Time')
xlabel('Time (seconds)')
ylabel('State')

x_0 = [0; 1.1; 0; 0];
[t, x] = ode45(@(t_x, x) (A - B*K)*x, tspan, x_0);
figure;
plot(t, x);
grid on;
grid minor
hl = legend('$x_c$','$\dot{x_c}$','$\phi$','$\dot{\phi}$');
set(hl, 'Interpreter', 'latex');
title('State vs Time')
xlabel('Time (seconds)')
ylabel('State')