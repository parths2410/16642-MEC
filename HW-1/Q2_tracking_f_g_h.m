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

Q = [10, 0, 0, 0;
     0, 5, 0, 0;
     0, 0, 10, 0;
     0, 0, 0, 5];
R = 2;

K = lqr(A, B, Q, R);

C = [39.3701, 0, 0, 0];

H = -inv(C * inv(A - B*K) * B);

t_final = 200;
dt = 0.01;
tspan = 0:dt:t_final;

x_0 = [0; 0; 0; 0];
[t, x] = ode45(@(t_x, x) odefn(t_x, x, gamma, alpha, beta, D, mu, H, K), tspan, x_0);

figure;
plot(t, x);
grid on;
grid minor;
hl = legend('$x_c$','$\dot{x_c}$','$\phi$','$\dot{\phi}$');
set(hl, 'Interpreter', 'latex');
title('State vs Time')
xlabel('Time (seconds)')
ylabel('State')

y = C.*x;
y_des = 20*square(2*pi*0.01*tspan);

figure;
plot(tspan, y(:, 1));
hold on;
plot(tspan, y_des);
grid on;
grid minor;
hl = legend('$y$','$y_desired$');
set(hl, 'Interpreter', 'latex');
title('Desired and Actual y')
xlabel('Time (seconds)')
ylabel('y_desired and y')

function dxdt = odefn(t, x, gamma, alpha, beta, D, mu, H, K)
    dxdt = zeros(4, 1);
    
    % x_c = x(1);
    phi = x(2);
    x_c_dot = x(3);
    phi_dot = x(4);

    y_d_t = 20*square(2*pi*0.01*t);

    v = H*y_d_t;
    u = -K*x + v;

    dxdt(1) = x_c_dot;
    dxdt(2) = phi_dot;
    dxdt(3) = (-alpha*mu*x_c_dot - alpha*beta*sin(phi)*(phi_dot^2) + alpha*u + beta*D*sin(phi)*cos(phi)) / (gamma*alpha - (beta^2)*(cos(phi))^2); 
    dxdt(4) = (-beta*mu*cos(phi)*x_c_dot - (beta^2)*cos(phi)*sin(phi)*(phi_dot)^2 + beta*cos(phi)*u + D*gamma*sin(phi)) / (gamma*alpha - (beta^2)*(cos(phi))^2);
end