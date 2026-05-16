% Mass-Spring-Damper System

% x_dot = A * x + B * u

m = 1;
mu = 0.5;
k = 5;

A = [0, 1;
    -k/m, -mu/m];

B = [0; 1/m];

% e) --- initial state = [0; 1] -- use expm to plot output of unforced system

t_final = 5;
dt = 0.01;
t = 0:dt:t_final;

x_0 = [0; 1];

y = zeros(2, numel(t));

for i = 1:length(t)
    y(:, i) = expm(A*t(i))*x_0;
end

figure;
plot(t, y(1, :));
hold on;
plot(t, y(2, :));
grid on;
grid minor;
hl = legend('$q$','$\dot{q}$');
set(hl, 'Interpreter', 'latex');


% f) place command to find K 
p = [-1 + 1j, -1 - 1j];

K = place(A, B, p);

K

% g) output under feedback law
t_final = 10;
dt = 0.01;
t = 0:dt:t_final;

x_0 = [1; 1];
y = zeros(2, numel(t));

for i = 1:length(t)
    y(:, i) = expm((A - B*K)*t(i))*x_0;
end

figure;
plot(t, y);
grid on;
grid minor
hl = legend('$q$','$\dot{q}$');
set(hl, 'Interpreter', 'latex');
