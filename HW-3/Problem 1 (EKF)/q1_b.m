clear;
clc;
clf;
close all;

calibration = load('calibration.mat');

t_gt = calibration.t_groundTruth;
q_gt = calibration.q_groundTruth;

u = calibration.u;

t_y = calibration.t_y;
y = calibration.y;

T = t_gt(2) - t_gt(1);
H = [1, 0, 0;
     0, 1, 0];
F = [1, 0, 0; 0, 1, 0; 0, 0, 1];


w = zeros(size(y));
for i = 10:10:length(t_gt)
    q_gt_k = q_gt(:, i);
    y_k = y(:, i/10);
    y_gt_k = H * q_gt_k;
    w_k = y_k - y_gt_k;
    w(:, i/10) = w_k;
end

W = cov(w');
% W

v = zeros([2, max(size(q_gt))]);
i = 1;
while i < (length(q_gt) - 1)
    u_k = u(:, i);
    q_k = q_gt(:, i);
    q_gt_k1 = q_gt(:, i+1);
    
    F = [1, 0, 0; 
         0, 1, 0;
         0, 0, 1];
    G = [T*cos(q_k(3)), 0;
         T*sin(q_k(3)), 0;
                     0, T;];
    L = [T*cos(q_k(3)), 0;
         T*sin(q_k(3)), 0;
                     0, T;];    

    q_hat_k1 = F * q_k + G * u_k;
    
    L_v_k = q_gt_k1 - q_hat_k1;

    v_k_1 = L_v_k(1) / L(1, 1);
    v_k_2 = L_v_k(3) / L(3, 2);

    v(:, i) = [v_k_1; v_k_2];
    i = i + 1;
end

V = cov(v');
% V