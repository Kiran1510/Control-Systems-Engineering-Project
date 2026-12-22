%% section 4.3: closed-loop estimator/controller (observer-based state feedback)
clear; clc; close all;

fprintf('=== section 4.3: observer-based state feedback ===\n\n');

% vehicle and tire parameters
m  = 342;
Jw = 1.13;
Rr = 0.33;
g  = 9.81;
FN = m*g;

% friction model parameters
c1 = 1.2801;
c2 = 23.99;
c3 = 0.52;
c4 = 0.03;

% equilibrium values
lambda_star = 0.2;
Vx_star     = 20;

mu_star = (c1*(1-exp(-c2*lambda_star)) - c3*lambda_star) * exp(-c4*Vx_star);
u_star = mu_star * FN * Rr * (1 + (1-lambda_star)*Jw/(m*Rr^2));

fprintf('u* = %.3f N*m, mu* = %.4f\n\n', u_star, mu_star);

% reduced-order observable subsystem: x_o = [Vx; lambda], y = lambda
Ao = [0.1883  1.4362;
      0.3178  2.7380];

Bo = [0;
      0.0146];

Co = [0 1];

% controller gain
K = [294.887  474.404];

Acl = Ao - Bo*K;
pc  = eig(Acl);

fprintf('K = [%.3f  %.3f]\n', K(1), K(2));
fprintf('controller poles:\n');
fprintf('  %.6f %+ .6fj\n', real(pc(1)), imag(pc(1)));
fprintf('  %.6f %+ .6fj\n\n', real(pc(2)), imag(pc(2)));

% observer gain
L = [401.871;
     22.926];

Aobs = Ao - L*Co;
pob  = eig(Aobs);

fprintf('L = [%.3f; %.3f]\n', L(1), L(2));
fprintf('observer poles:\n');
fprintf('  %.6f %+ .6fj\n', real(pob(1)), imag(pob(1)));
fprintf('  %.6f %+ .6fj\n\n', real(pob(2)), imag(pob(2)));

% control saturation limits
u_min = 0;
u_max = 1200;

% simulation setup
t_sim = 5.0;
dt    = 0.001;
t     = 0:dt:t_sim;
N     = numel(t);

% initial conditions
x0 = [19.5;    % initial velocity
      0.30];   % initial slip ratio

xhat0 = [Vx_star;
         x0(2)];

% closed loop with observer feedback, simulated exactly as one linear
% system in deviation coordinates (du = -K*dxhat):
%   ddx/dt    = Ao*dx - Bo*K*dxhat
%   ddxhat/dt = L*Co*dx + (Ao - Bo*K - L*Co)*dxhat
x_star = [Vx_star; lambda_star];
A_aug = [Ao, -Bo*K; L*Co, Ao - Bo*K - L*Co];
[~, ~, xs] = lsim(ss(A_aug, zeros(4,1), eye(4), 0), zeros(1,N), t, [x0 - x_star; xhat0 - x_star]);
x    = xs(:,1:2).' + x_star;
xhat = xs(:,3:4).' + x_star;
y    = Co*x;
u    = u_star - K*(xhat - x_star);

% the linear simulation is only valid while the torque stays inside the limits
if any(u < u_min | u > u_max)
    error('torque saturates; the linear (lsim) simulation does not apply');
end

% performance metrics
lambda_traj = x(2,:);
lambda_ss   = lambda_star;

% settling time (2% band): time after which slip stays inside the band
tol = 0.02*abs(lambda_ss);
in_band   = abs(lambda_traj - lambda_ss) <= tol;
first_idx = find(in_band, 1, 'first');
last_out  = find(~in_band, 1, 'last');
if isempty(last_out)
    ts_actual = t(1);
elseif last_out == numel(t)
    ts_actual = NaN;              % still outside the band at the end
else
    ts_actual = t(last_out + 1);  % last exit; stays inside after this
end

% overshoot and steady-state error
overshoot = (max(lambda_traj) - lambda_ss)/lambda_ss*100;
ss_error = abs(lambda_traj(end) - lambda_ss);

% torque range
umin = min(u);
umax = max(u);

fprintf('performance (observer-based):\n');
fprintf('  overshoot = %.2f %%\n', overshoot);
fprintf('  ss error  = %.6f\n', ss_error);
if isnan(ts_actual)
    fprintf('  ts(2%%)    = not settled within %.1f s\n', t_sim);
else
    fprintf('  ts(2%%)    = %.3f s\n', ts_actual);
end
if ~isempty(first_idx)
    fprintf('  first entry into 2%% band = %.3f s\n', t(first_idx));
end
fprintf('\n');

fprintf('control effort:\n');
fprintf('  u* = %.2f N*m\n', u_star);
fprintf('  u range = [%.2f, %.2f] N*m\n', umin, umax);
fprintf('  saturation = [%.1f, %.1f] N*m\n\n', u_min, u_max);

% add comparison to section 4.1
fprintf('comparison to section 4.1 (perfect state feedback):\n');
fprintf('  4.1 overshoot: 176.39%%, 4.3 overshoot: %.2f%%\n', overshoot);
fprintf('  4.1 ts: 2.685s, 4.3 ts: %.3fs\n', ts_actual);
fprintf('  difference: %.2f%% less overshoot, %.3fs slower\n\n', 176.39-overshoot, ts_actual-2.685);

% plotting results - clean 2x2 layout
figure('Position', [100 100 1200 700]);

% velocity tracking
subplot(2,2,1);
plot(t, x(1,:), 'LineWidth', 2); hold on;
plot(t, xhat(1,:), '--', 'LineWidth', 2);
yline(Vx_star, 'r--', 'LineWidth', 1.5);
grid on;
xlabel('Time (s)');
ylabel('Velocity Vx (m/s)');
title('Velocity: true vs estimated');
legend('Vx (true)', 'Vxhat (estimated)', 'Vx* (equilibrium)', 'Location', 'best');

% slip ratio tracking
subplot(2,2,2);
plot(t, x(2,:), 'LineWidth', 2); hold on;
yline(lambda_star, 'r--', 'LineWidth', 1.5);
yline(lambda_star+tol, 'g:', 'LineWidth', 1.2);
yline(lambda_star-tol, 'g:', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Slip Ratio lambda');
title('Slip tracking (2 percent band)');
legend('lambda', 'lambda*', 'pm 2 percent band', 'Location', 'best');

% control input
subplot(2,2,3);
plot(t, u, 'LineWidth', 2); hold on;
yline(u_star, 'r--', 'LineWidth', 1.5);
yline(u_min, 'k:', 'LineWidth', 1.2);
yline(u_max, 'k:', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('Torque u (Nm)');
title('Control input (torque)');
legend('u(t)', 'u*', 'limits', 'Location', 'best');

% tracking error
subplot(2,2,4);
e = x(2,:) - lambda_star;
plot(t, e, 'LineWidth', 2); hold on;
yline(0, 'r--', 'LineWidth', 1.5);
yline(tol, 'g:', 'LineWidth', 1.2);
yline(-tol, 'g:', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)');
ylabel('error e = lambda - lambda*');
title('Tracking error');
legend('error', '0', 'pm 2 percent band', 'Location', 'best');

sgtitle('Section 4.3: Closed-loop Estimator/Controller (Observer-based State Feedback)', ...
    'FontSize', 14, 'FontWeight', 'bold');