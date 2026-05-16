% use 4th order RUnge-Kutta method to solve the mass spring equation
% note, y[k] is actually y(k+2)
clear

T = 0.1;  % sampling interval
tf = 100000;  % final time

% set initial conditions
x(:,1) = [1; 0];
t(1) = 0;

% iteratively solve using Euler's method
for k = 1:ceil(tf/T);
  x1 = x(1,k);
  x2 = x(2,k);
  k1 = T*f(x(:,k));
  k2 = T*f(x(:,k)+k1/2);
  k3 = T*f( x(:,k)+k2/2 );
  k4 = T*f(x(:,k)+k3);
  x(:,k+1) = x(:,k) + k1/6 + k2/3 + k3/3 + k4/6;
  t(k+1) = t(k) + T;
end

figure(1)
plot(t(990001:1000000),x(1,990001:1000000),'ro')
hold on
plot(t(990001:1000000),cos(t(990001:1000000)),'b')
hold off
axis([99900,100000,-1.5,1.5]);
grid
xlabel('time (seconds)')
legend('approximate solution', 'exact solution')
title('performance of 4th order Runge-Kutta method, T = 0.1')

function x_dot = f(x)
% state equation for mass-spring example

x_dot = [x(2); -x(1)];
end
