    clc;
close all;
clear;

s = tf('s');
G = (24*s + 36) / (s^4 + 16*s^3 + 97*s^2 + 228*s + 180);

% n = [24, 36];
% d = [1, 16, 97, 228, 180];
% G = tf(n, d);

% step(G);

Kp = 6;
Ki = 12;
Kd = 0.4;

H = pid(Kp, Ki, Kd);
T = feedback(H*G, 1);

T

t = 0:0.01:10;
[y, t] = step(T, t);

figure;
step(T, t);
hold on;
xline(1, 'r');
yline(1.05, 'r');

stepinfo = stepinfo(T);
stepinfo;

steady_state = y(end);
steady_state_error = 1.00 - steady_state;
