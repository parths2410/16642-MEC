% use Euler's method to solve the mass spring equation
% note, y[k] is actually y(k+2)
clear

T = 0.1;  % sampling interval
tf = 1000;  % final time

% set initial conditions
x(:,1) = [1; 0];
t(1) = 0;

% iteratively solve using Euler's method
for k = 1:ceil(tf/T);
  x1 = x(1,k);
  x2 = x(2,k);
  k1 = T*f(x(:,k));
  k2 = T*f(x(:,k)+k1/2);
  x(:,k+1) = x(:,k) + k2;
  t(k+1) = t(k) + T;
end

figure(1)
plot(t(9001:10000),x(1,9001:10000),'ro')
hold on
plot(t(9001:10000),cos(t(9001:10000)),'b')
hold off
grid
xlabel('time (seconds)')
ylabel('mass position (q)')
legend('approximate solution', 'exact solution')
title('performance of midpoint method, T = 0.1')
set(gca,'fontsize',16)