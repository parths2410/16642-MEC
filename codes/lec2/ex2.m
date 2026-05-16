% use Euler's method to numerically solve 
% mass-spring-damper system with 
% m = 1
% mu = 0
% k = 1
% T = 0.1

clear

% first, solve it for T = 0.1

T = 0.1;  % sampling interval
tf = 20;  % final time

% set initial conditions
x(:,1) = [1; 0];
t(1) = 0;

% iteratively solve using Euler's method
for k = 1:ceil(tf/T)
  x1 = x(1,k);
  x2 = x(2,k);
  x(:,k+1) = x(:,k) + T*[x2; -x1];
  t(k+1) = t(k) + T;
end

figure(1)
plot(t,x(1,:),'ro')
hold on
plot(t,cos(t),'b')
hold off
axis([0 20 -3 3]);
grid
xlabel('time (seconds)')
ylabel('mass position (q)')
legend('approximate solution', 'exact solution')
title('performance of Euler'' method, T = 0.1')
set(gca,'fontsize',16)
pause

% now show phase plane plot
figure(2)
hexact = plot(cos(t), sin(t),'k');
hold on
happrox = plot(x(1,:),x(2,:),'ro');
plot(x(1,:),x(2,:),'r');
axis equal
axis(1.5*[-1 1 -1 1]);
hold off
grid
xlabel('mass position (q)')
ylabel('mass velocity (q dot)')
legend([happrox, hexact], 'approximate solution', 'exact solution')
title('phase plane plot of Euler method, T = 0.1')
set(gca,'fontsize',16)
pause

% now, solve it for T = 0.5 and show exagerated phase
% plane plot

T = 0.5;  % sampling interval
tf = 5;  % final time

% set initial conditions
z(:,1) = [1; 0];
t(1) = 0;

% iteratively solve using Euler's method
for k = 1:ceil(tf/T)
  z1 = z(1,k);
  z2 = z(2,k);
  z(:,k+1) = z(:,k) + T*[z2; -z1];
  t(k+1) = t(k) + T;
end

figure(3)
hexact = plot(cos(0:0.01:2*pi), sin(0:0.01:2*pi),'k');
hold on
r2 = norm(z(:,2));
r3 = norm(z(:,3));
plot(r2*cos(0:0.01:2*pi), r2*sin(0:0.01:2*pi),'k--')
plot(r3*cos(0:0.01:2*pi), r3*sin(0:0.01:2*pi),'k--')
happrox = plot(z(1,:),z(2,:),'ro');
plot(z(1,:),z(2,:),'r');
axis equal
axis(1.5*[-1 1 -1 1]);
hold off
grid
xlabel('mass position (q)')
ylabel('mass velocity (q dot)')
legend([happrox, hexact], 'approximate solution', 'exact solution')
title('phase plane plot of Euler method, T = 0.5')
set(gca,'fontsize',16)