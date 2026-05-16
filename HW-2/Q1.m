close all;
clear;
clc;

s = tf('s');
T = (s^2 + 6*s + 100) / (2*s^2 + 22*s + 200);
step(T);

stepinfo = stepinfo(T);

p = pole(T / s);
z = zero(T / s);