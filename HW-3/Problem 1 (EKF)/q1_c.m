clear;
clc;
clf;
close all;

W = [1.8817, 0.0632;
     0.0632, 2.1384];

V = [0.2590, 0.0010;
     0.0010, 0.0625];

kfData = load('kfData.mat');

t = kfData.t;
u = kfData.u;
t_y = kfData.t_y;
y = kfData.y;

q_gt = kfData.q_groundtruth;

T = t(2) - t(1);

mu_k1 = zeros(size(q_gt));
sigma_k1 = zeros([3, 3, max(size(t))]);

q = [0.355;
    -1.590;
     0.682];

P = [25,  0,     0;
      0, 25,     0;
      0,  0, 0.154];

mu_(:, 1) = q;
sigma_(:, :, 1) = P;

j = 1;
update = 0;
for k = 1:length(u)
    t_k = t(k);
    u_k = u(:, k);

    mu_kk = mu_(:, k);
    sigma_kk = sigma_(:,:, k);

    F = [1, 0, -T * sin(mu_kk(3)) * u(1); 
         0, 1,  T * cos(mu_kk(3)) * u(1);
         0, 0, 1];
    G = [T*cos(mu_kk(3)), 0;
         T*sin(mu_kk(3)), 0;
                   0, T;];
    L = [T*cos(mu_kk(3)), 0;
         T*sin(mu_kk(3)), 0;
                   0, T;];    
    H = [1, 0, 0;
         0, 1, 0];

    mu_k1k = motion_model(mu_kk, u_k, T);
    sigma_k1k = (F * sigma_kk * F') + (L * V * L');
    
    mu = mu_k1k;
    sigma = sigma_k1k;

    if (t_k == t_y(j))
        y_k1 = y(:, j);
        
        K = sigma_k1k * H' / (H * sigma_k1k * H' + W);
        mu_k1k1 = mu_k1k + K*(y_k1 - H*mu_k1k);
        sigma_k1k1 = (eye(3) - K*H) * sigma_k1k;

        mu = mu_k1k1;
        sigma = sigma_k1k1;

        j = j + 1;
    end

    mu_(:, k+1) = mu;
    sigma_(:, :, k+1) = sigma;
    
    update = 0;
end


figure;
plot(q_gt(1,:),q_gt(2,:), 'green');
hold;
plot(mu_(1,:),mu_(2,:), 'blue', LineWidth=2);
% hold;
scatter(y(1, :), y(2, :), 'red');
title("Plotting y_r vs x_r for the EKF");
xlabel("x");
ylabel("y");
legend('gt', 'ekf', 'gps');
grid on;

disp(T)
function q_1 = motion_model(q, u, dt)
    q_1 = [q(1) + dt * (u(1)) * cos(q(3));
           q(2) + dt * (u(1)) * sin(q(3));
           q(3) + dt * (u(2))];
end
