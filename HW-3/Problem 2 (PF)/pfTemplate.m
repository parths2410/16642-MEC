function M = pfTemplate()
% template and helper functions for 16-642 PS3 problem 2

rng(0); % initialize random number generator

b1 = [5,5]; % position of beacon 1
b2 = [15,5]; % position of beacon 2

% load pfData.mat
pf = load('pfData.mat');

q_groundTruth = pf.q_groundTruth;
t = pf.t;
u = pf.u;
y = pf.y;
numSteps = max(size(t));

% initialize movie array
M(numSteps) = struct('cdata',[],'colormap',[]);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%         put particle filter initialization code here                    %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

numParticles = 1000;

% initialize particles
particles = zeros(3, numParticles);
particles(1, :) = 20*rand(1, numParticles);
particles(2, :) = 10*rand(1, numParticles);
particles(3, :) = 2*pi*rand(1, numParticles);

% here is some code to plot the initial scene
figure(1)
clf;
plotParticles(particles); % particle cloud plotting helper function
hold on
plot([b1(1),b2(1)],[b1(2),b2(2)],'s',...
    'LineWidth',2,...
    'MarkerSize',10,...
    'MarkerEdgeColor','r',...
    'MarkerFaceColor',[0.5,0.5,0.5]);
drawRobot(q_groundTruth(:,1), 'cyan'); % robot drawing helper function
axis equal
axis([0 20 0 10])
M(1) = getframe; % capture current view as movie frame
pause
disp('hit return to continue')

T = t(2) - t(1);
robot_trajectory = zeros(size(q_groundTruth));

mu = 0;
motion_sigma = 0.2;
measure_sigma = 0.27;
pf_sigma = 1; 

y_err = zeros(size(y));

% iterate particle filter in this loop
for k = 2:numSteps
    u_k = u(:, k-1);
    q_gt_k = q_groundTruth(:, k);

    y_gt_k = measurementModel(q_gt_k, b1, b2, [0, 0]);

    y_err(:, k) = y_gt_k - y(:, k);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %              put particle filter prediction step here               %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % predict particles
    v1 = mu + sqrt(motion_sigma) .* randn(1, numParticles);
    v2 = mu + sqrt(motion_sigma) .* randn(1, numParticles);
    v3 = mu + sqrt(motion_sigma) .* randn(1, numParticles);
    for i = 1:numParticles
        V = [v1(i), v2(i), v3(i)];
        particles(:, i) = motionModel(particles(:, i), u_k, T, V);
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %                put particle filter update step here                 %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % update weights
    h_x = zeros(2, numParticles);
    y_arr = zeros(2, numParticles);
    w1 = mu + sqrt(measure_sigma) * randn(1, numParticles);
    w2 = mu + sqrt(measure_sigma) * randn(1, numParticles);
    for i = 1:numParticles
        W = [w1(i), w2(i)];
        h_x(:, i) = measurementModel(particles(:, i), b1, b2, W);
        y_arr(:, i) = y(:, k);
    end

    p_1 = normpdf(h_x(1, :), y_arr(1, :), pf_sigma);
    p_2 = normpdf(h_x(2, :), y_arr(2, :), pf_sigma);
    weights = p_1 .* p_2;    
    
    weights = weights / sum(weights);
    CW = cumsum(weights);

    % resample particles
    resampled_particles = zeros(size(particles));
    for i = 1:numParticles
        z = rand;
        j = find(CW >= z, 1);
        resampled_particles(:, i) = particles(:, j);
    end
    particles = resampled_particles;
    
    % get current pose estimate
    robot_estimate = zeros(3, 1);
    robot_estimate(1) = sum(particles(1, :) .* weights);
    robot_estimate(2) = sum(particles(2, :) .* weights);
    robot_estimate(3) = sum(particles(3, :) .* weights);
    robot_trajectory(:, k) = robot_estimate;

    % 
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % plot particle cloud, robot, robot estimate, and robot trajectory here %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    clf;
    plotParticles(particles); % particle cloud plotting helper function
    hold on;
    drawRobot(robot_estimate, 'red');
    drawRobot(q_groundTruth(:,k), 'cyan'); % robot drawing helper function

    plot(pf.q_groundTruth(1,1:k), pf.q_groundTruth(2,1:k), 'g');
    plot(robot_trajectory(1,2:k), robot_trajectory(2,2:k), 'r');


    plot([b1(1),b2(1)],[b1(2),b2(2)],'s',...
        'LineWidth',2,...
        'MarkerSize',10,...
        'MarkerEdgeColor','r',...
        'MarkerFaceColor',[0.5,0.5,0.5]);
    axis equal
    axis([0 20 0 10])


    % capture current figure and pause
    M(k) = getframe; % capture current view as movie frame
    pause
    disp('hit return to continue')
        
end

cov_y_err = cov(y_err');
disp(cov_y_err);

disp("Creating Video")
% when you're ready, the following block of code will export the created 
% movie to an mp4 file
videoOut = VideoWriter('result.avi','Motion JPEG AVI');
videoOut.FrameRate=5;
open(videoOut);
for k=1:numSteps
  writeVideo(videoOut,M(k));
end
close(videoOut);


% helper function to plot a particle cloud
function plotParticles(particles)
plot(particles(1, :), particles(2, :), 'go')
line_length = 0.1;
quiver(particles(1, :), particles(2, :), line_length * cos(particles(3, :)), line_length * sin(particles(3, :)))


% helper function to plot a differential drive robot
function drawRobot(pose, color)
    
% draws a SE2 robot at pose
x = pose(1);
y = pose(2);
th = pose(3);

% define robot shape
robot = [-1 .5 1 .5 -1 -1;
          1  1 0 -1  -1 1 ];
tmp = size(robot);
numPts = tmp(2);
% scale robot if desired
scale = 0.5;
robot = robot*scale;

% convert pose into SE2 matrix
H = [ cos(th)   -sin(th)  x;
      sin(th)    cos(th)  y;
      0          0        1];

% create robot in position
robotPose = H*[robot; ones(1,numPts)];

% plot robot
plot(robotPose(1,:),robotPose(2,:),'k','LineWidth',2);
rFill = fill(robotPose(1,:),robotPose(2,:), color);
alpha(rFill,.2); % make fill semi transparent

function q_1 = motionModel(q, u, dt, v)
    q_1 = [q(1) + dt*(u(1) + v(1))*cos(q(3)) - dt*v(3)*sin(q(3));
           q(2) + dt*(u(1) + v(1))*sin(q(3)) + dt*v(3)*cos(q(3));
           q(3) + dt*(u(2) + v(2))];

function h_x = measurementModel(q, b1, b2, w)
     h_x = [sqrt((q(1) - b1(1)).^2 + (q(2) - b1(2)).^2) + w(1);
            sqrt((q(1) - b2(1)).^2 + (q(2) - b2(2)).^2) + w(2)];