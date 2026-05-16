close all;
clear;
clc;

% variables
gamma = 2;
alpha = 1;
beta = 1;
D = 1;
mu = 3;


A = [0, 0, 1, 0;
     0, 0, 0, 1;
     0, 1, -3, 0;
     0, 2, -3, 0];

B = [0;
    0;
    1;
    1];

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
[t, x] = ode45(@(t_x, x) odefn(t_x, x, gamma, alpha, beta, D, mu, K), tspan, x_0);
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
[t, x] = ode45(@(t_x, x) odefn(t_x, x, gamma, alpha, beta, D, mu, K), tspan, x_0);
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
[t, x] = ode45(@(t_x, x) odefn(t_x, x, gamma, alpha, beta, D, mu, K), tspan, x_0);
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
[t, x] = ode23s(@(t_x, x) odefn(t_x, x, gamma, alpha, beta, D, mu, K), tspan, x_0);
figure;
plot(t, x);
grid on;
grid minor
hl = legend('$x_c$','$\dot{x_c}$','$\phi$','$\dot{\phi}$');
set(hl, 'Interpreter', 'latex');
title('State vs Time')
xlabel('Time (seconds)')
ylabel('y_desired and x_c')

function dxdt = odefn(t, x, gamma, alpha, beta, D, mu, K)
    dxdt = zeros(4, 1);
    
    % x_c = x(1);
    phi = x(2);
    x_c_dot = x(3);
    phi_dot = x(4);

    u = -K*x;

    dxdt(1) = x_c_dot;
    dxdt(2) = phi_dot;
    dxdt(3) = (-alpha*mu*x_c_dot - alpha*beta*sin(phi)*(phi_dot^2) + alpha*u + beta*D*sin(phi)*cos(phi)) / (gamma*alpha - ((beta^2)*(cos(phi))^2)); 
    dxdt(4) = (-beta*mu*cos(phi)*x_c_dot - (beta^2)*cos(phi)*sin(phi)*(phi_dot)^2 + beta*cos(phi)*u + D*gamma*sin(phi)) / (gamma*alpha - ((beta^2)*(cos(phi))^2));
end