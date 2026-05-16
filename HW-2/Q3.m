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

C = [39.3701, 0, 0, 0];

Q = [10, 0, 0, 0;
     0, 5, 0, 0;
     0, 0, 10, 0;
     0, 0, 0, 5];
R = 2;

K_c = lqr(A, B, Q, R);
lambda_c = eig(A - (B*K_c));

mf = 4;
lambda_o = mf*lambda_c;
K_o = place(A', C', lambda_o);
    
K_ff = -inv(C * inv(A - B*K_c) * B);

t_final = 200;
dt = 0.01;
tspan = 0:dt:t_final;

x_0 = [0; 0; 0; 0];
x_hat_0 = [0.01; 0.01; 0.01; 0.01];
x_all_0 = [x_0; x_hat_0];
[t, x_all] = ode45(@(t_x, x)odefn(t_x, x, gamma, alpha, beta, C, D, mu, K_ff, K_c, K_o), tspan, x_all_0);

x_ = x_all(:, 1:4);
x_hat = x_all(:, 5:8);

y = C.*x_;
y_des = pathgen(tspan);

figure;
plot(t, x_(:, 1));
hold on;
plot(t, x_hat(:, 1));
grid on;
grid minor;
hl = legend('$x_c$','$\hat{x_c}$');
set(hl, 'Interpreter', 'latex');
xlabel('Time (seconds)')
ylabel('x_c and x_c-hat')
title('x_c and x_c-hat vs Time')

figure;
plot(t, x_(:, 2));
hold on;
plot(t, x_hat(:, 2));
grid on;
grid minor;
hl = legend('$\phi$','$\hat{\phi}$');
set(hl, 'Interpreter', 'latex');
xlabel('Time (seconds)')
ylabel('phi and phi-hat')
title('phi and phi-hat vs Time')

figure;
plot(t, x_(:, 3));
hold on;
plot(t, x_hat(:, 3));
grid on;
grid minor;
hl = legend('$\dot{x_c}$','$\dot{\hat{x_c}}$');
set(hl, 'Interpreter', 'latex');
xlabel('Time (seconds)')
ylabel('x_c-dot and x_c-hat-dot')
title('x_c-dot and x_c-hat-dot vs Time')

figure;
plot(t, x_(:, 4));
hold on;
plot(t, x_hat(:, 4));
grid on;
grid minor;
hl = legend('$\dot{\phi}$','$\dot{\hat{\phi}}$');
set(hl, 'Interpreter', 'latex');
xlabel('Time (seconds)')
ylabel('phi_{dot} and phi-hat_{dot}')
title('phi_{dot} and phi-hat_{dot} vs Time')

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
ylabel('y_{desired} and y')

function y = pathgen(t)
    y = 20*square(2*pi*0.01*t);
end

function dxdt = odefn(t, x, gamma, alpha, beta, C, D, mu, K_ff, K_c, K_o)
    dxdt = zeros(8, 1);
    
    x_ = x(1:4);
    x_hat = x(5:8);

    % x_c = x_(1);
    phi = x_(2);
    x_c_dot = x_(3);
    phi_dot = x_(4);

    % x_c_hat = x_hat(1);
    phi_hat = x_hat(2);
    x_c_hat_dot = x_hat(3);
    phi_hat_dot = x_hat(4);
    

    y_d_t = pathgen(t);
    
    y = C * x_;
    et = K_o * (y - C*x_hat);

    v = K_ff*y_d_t;
    u = -K_c*x_hat + v;

    dxdt(1) = x_c_dot;
    dxdt(2) = phi_dot;
    dxdt(3) = (-alpha*mu*x_c_dot - alpha*beta*sin(phi)*(phi_dot^2) + alpha*u + beta*D*sin(phi)*cos(phi)) / (gamma*alpha - (beta^2)*(cos(phi))^2); 
    dxdt(4) = (-beta*mu*cos(phi)*x_c_dot - (beta^2)*cos(phi)*sin(phi)*(phi_dot)^2 + beta*cos(phi)*u + D*gamma*sin(phi)) / (gamma*alpha - (beta^2)*(cos(phi))^2);

    dxdt(5) = x_c_hat_dot + et(1);
    dxdt(6) = phi_hat_dot + et(2);
    dxdt(7) = (-alpha*mu*x_c_hat_dot - alpha*beta*sin(phi_hat)*(phi_hat_dot^2) + alpha*u + beta*D*sin(phi_hat)*cos(phi_hat)) / (gamma*alpha - (beta^2)*(cos(phi_hat))^2) + et(3); 
    dxdt(8) = (-beta*mu*cos(phi_hat)*x_c_hat_dot - (beta^2)*cos(phi_hat)*sin(phi_hat)*(phi_hat_dot)^2 + beta*cos(phi_hat)*u + D*gamma*sin(phi_hat)) / (gamma*alpha - (beta^2)*(cos(phi_hat))^2) + et(4);
end