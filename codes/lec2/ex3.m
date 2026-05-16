% use midpoint method to numerically solve 
% mass-spring-damper system with 
% m = 1
% mu = 0
% k = 1
% T = 0.1

clear

T = 0.1;  % sampling interval
tf = 20;  % final time

% set initial conditions
x(:,1) = [1; 0];
t(1) = 0;

% iteratively solve using Euler's method
for k = 1:ceil(tf/T)
  x1 = x(1,k);
  x2 = x(2,k);
  k1 = T*f(x(:,k));
  k2 = T*f(x(:,k)+k1/2);
  x(:,k+1) = x(:,k) + k2;
  t(k+1) = t(k) + T;
end

figure(1)
plot(t,x(1,:),'ro')
hold on
plot(t,cos(t),'b')
hold off
axis([0,20,-1.5,1.5]);
grid
xlabel('time (seconds)')
ylabel('mass position (q)')
legend('approximate solution', 'exact solution')
title('performance of midpoint method, T = 0.1')
set(gca,'fontsize',16)