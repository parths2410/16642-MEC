clc;
close all;
clear;

s = tf('s');
H = 5 / (s^2 + 25);

t = 0:0.01:10;

u1 = 5*cos(12*t + 1);
u2 = 5*sin(5*t + 1);

figure;
lsim(H, u1, t)
grid on;

figure;
lsim(H, u2, t)
grid on;