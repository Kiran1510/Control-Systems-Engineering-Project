%% section 4.5: disturbance/parameter variation on CNL plant
clear; clc; close all;

fprintf('=== section 4.5: nonlinear plant + friction drop disturbance ===\n\n');

% vehicle and tire parameters
m  = 342;
Jw = 1.13;
R  = 0.33;
g  = 9.81;
FN = m*g;

% nominal (dry asphalt) friction parameters
c_dry = struct('c1',1.2801,'c2',23.99,'c3',0.52,'c4',0.03);

% disturbed (wet road) friction parameters
c_wet = struct('c1',0.70,'c2',15.00,'c3',0.35,'c4',0.03);

t_switch = 0.5;     % seconds: dry -> wet

% operating point
lambda_star = 0.2;
Vx_star     = 20;

mu_star = mu_friction(lambda_star, Vx_star, c_dry);
u_star = mu_star * FN * R * (1 + (1-lambda_star)*Jw/(m*R^2));

fprintf('operating point (designed about dry road):\n');
fprintf('  Vx* = %.3f m/s, lambda* = %.3f\n', Vx_star, lambda_star);
fprintf('  mu*(dry) = %.4f\n', mu_star);
fprintf('  u* = %.3f N*m\n\n', u_star);

% reduced-order controller/observer
Ao = [0.1883  1.4362;
      0.3178  2.7380];
Bo = [0; 0.0146];
Co = [0 1];

% controller design
ts   = 2.0;
zeta = 0.9;
wn   = 4/(zeta*ts);

pc1 = -zeta*wn + 1i*wn*sqrt(1-zeta^2);
pc2 = -zeta*wn - 1i*wn*sqrt(1-zeta^2);
K   = place(Ao, Bo, [pc1 pc2]);

Acl = Ao - Bo*K;
p_cl = eig(Acl);

% observer design
alpha = 5.0;
p_obs = alpha * p_cl;
L = place(Ao', Co', p_obs).';

fprintf('controller K = [%.3f  %.3f]\n', K(1), K(2));
fprintf('controller poles:\n  %.6f%+.6fj\n  %.6f%+.6fj\n', real(p_cl(1)), imag(p_cl(1)), real(p_cl(2)), imag(p_cl(2)));
fprintf('observer L = [%.3f; %.3f]\n', L(1), L(2));
p_ob = eig(Ao - L*Co);
fprintf('observer poles:\n  %.6f%+.6fj\n  %.6f%+.6fj\n\n', real(p_ob(1)), imag(p_ob(1)), real(p_ob(2)), imag(p_ob(2)));

% simulation setup
t_sim = 5.0;
dt    = 0.001;
t     = 0:dt:t_sim;
N     = numel(t);

% saturation
u_min = 0.0;
u_max = 1200.0;

% initial conditions
Sx0     = 0;
Vx0     = 19.5;
lambda0 = 0.30;

x_true   = zeros(3, N);
x_true(:,1) = [Sx0; Vx0; lambda0];

% observer state in deviation coordinates
xhat_dev = zeros(2, N);
xhat_dev(:,1) = [0; 0];

% main simulation: nonlinear plant + linear observer, integrated with ode45
% (tight tolerances) and sampled every dt; the friction parameters switch at
% t_switch, so the two segments are integrated separately
p = struct('u_star',u_star, 'K',K, 'u_min',u_min, 'u_max',u_max, ...
           'lambda_star',lambda_star, 'Ao',Ao, 'Bo',Bo, 'Co',Co, 'L',L, ...
           'g',g, 'R',R, 'Jw',Jw, 'FN',FN);
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
k_sw = find(t >= t_switch, 1);
[~, Z1] = ode45(@(~, z) closed_loop_rhs(z, p, c_dry), t(1:k_sw), [x_true(:,1); xhat_dev(:,1)], opts);
[~, Z2] = ode45(@(~, z) closed_loop_rhs(z, p, c_wet), t(k_sw:end), Z1(end,:).', opts);
Z = [Z1; Z2(2:end,:)];
x_true   = Z(:,1:3).';
xhat_dev = Z(:,4:5).';
u        = min(max(u_star - K*xhat_dev, u_min), u_max);

% convert to absolute for plotting
lam_tr = x_true(3,:);
lamhat_tr = lambda_star + xhat_dev(2,:);

% performance metrics
tol = 0.02*abs(lambda_star);

% settling time: time after which slip stays inside the 2% band
in_band   = abs(lam_tr - lambda_star) <= tol;
first_idx = find(in_band, 1, 'first');
last_out  = find(~in_band, 1, 'last');
if isempty(last_out)
    ts_actual = t(1);
elseif last_out == numel(t)
    ts_actual = NaN;              % still outside the band at the end
else
    ts_actual = t(last_out + 1);  % last exit; stays inside after this
end

overshoot = (max(lam_tr) - lambda_star) / lambda_star * 100;
ss_err = abs(lam_tr(end) - lambda_star);

fprintf('performance (4.5 disturbed nonlinear):\n');
fprintf('  overshoot = %.2f %%\n', overshoot);
fprintf('  ss error  = %.6f\n', ss_err);
if isnan(ts_actual)
    fprintf('  ts(2%%)    = not settled within %.1f s\n', t_sim);
else
    fprintf('  ts(2%%)    = %.3f s\n', ts_actual);
end
if ~isempty(first_idx)
    fprintf('  first entry into 2%% band = %.3f s\n', t(first_idx));
end
fprintf('control effort:\n');
fprintf('  u range = [%.2f, %.2f] N*m\n\n', min(u), max(u));

% add comparison to section 4.4
fprintf('comparison to section 4.4 (no disturbance):\n');
fprintf('  4.4 overshoot: 50.09%%, 4.5 overshoot: %.2f%%\n', overshoot);
fprintf('  4.4 ts: not settled within 5.0 s, 4.5 ts: ');
if isnan(ts_actual)
    fprintf('not settled within %.1f s\n', t_sim);
else
    fprintf('%.3fs\n', ts_actual);
end
fprintf('  friction switches dry->wet at t=%.2fs\n\n', t_switch);

% plotting results - clean 1x3 horizontal layout
figure('Position',[100 100 1400 400]);

% slip ratio tracking
subplot(1,3,1);
plot(t, lam_tr, 'LineWidth', 2); hold on;
plot(t, lamhat_tr, '--', 'LineWidth', 2);
yline(lambda_star, 'r--', 'LineWidth', 1.5);
yline(lambda_star+tol, 'g:', 'LineWidth', 1);
yline(lambda_star-tol, 'g:', 'LineWidth', 1);
xline(t_switch, 'color', [1 1 0], 'LineStyle', '--', 'LineWidth', 2);
grid on;
xlabel('Time (s)'); ylabel('lambda');
title('Slip ratio: true vs estimated');
legend('lambda (true)', 'lambdahat (estimated)', 'lambda* (equilibrium)', 'pm 2 percent band', 'friction drop', 'Location','best');

% control torque
subplot(1,3,2);
plot(t, u, 'LineWidth', 2); hold on;
yline(u_star, 'r--', 'LineWidth', 1.5);
yline(u_max, 'c:', 'LineWidth', 1.0);
yline(u_min, 'c:', 'LineWidth', 1.0);
xline(t_switch, 'color', [1 1 0], 'LineStyle', '--', 'LineWidth', 2);
grid on;
xlabel('Time (s)'); ylabel('u (Nm)');
title('Control input (with saturation)');
legend('u(t)', 'u*', 'limits', 'friction drop', 'Location','best');

% tracking error
subplot(1,3,3);
err = lam_tr - lambda_star;
plot(t, err, 'LineWidth', 2); hold on;
yline(0, 'r--', 'LineWidth', 1.5);
yline(tol, 'g:', 'LineWidth', 1);
yline(-tol, 'g:', 'LineWidth', 1);
xline(t_switch, 'color', [1 1 0], 'LineStyle', '--', 'LineWidth', 2);
grid on;
xlabel('Time (s)'); ylabel('error e = lambda - lambda*');
title('Tracking error');
legend('error','0','pm 2 percent band','friction drop','Location','best');

sgtitle(sprintf('Section 4.5: Disturbed CNL plant (dry->wet at t=%.2fs) with observer-based controller', t_switch), ...
    'FontSize', 14, 'FontWeight', 'bold');

%% local functions
function mu = mu_friction(lambda, Vx, c)
    % keep lambda in reasonable range
    lam = max(min(lambda, 1.0), -0.2);
    
    mu = (c.c1*(1-exp(-c.c2*lam)) - c.c3*lam) * exp(-c.c4*Vx);
    
    % clamp mu to physical bounds
    mu = max(min(mu, 1.5), -1.5);
end

function dz = closed_loop_rhs(z, p, c_now)
    Vx       = z(2);
    lambda   = z(3);
    xhat_dev = z(4:5);

    % nonlinear friction
    mu = mu_friction(lambda, Vx, c_now);

    % control law using estimated deviation state, with saturation
    u_cmd = min(max(p.u_star - p.K*xhat_dev, p.u_min), p.u_max);

    % nonlinear plant dynamics
    Vx_safe = max(Vx, 0.5);

    Sx_dot = Vx;
    Vx_dot = -mu * p.g;

    w = (1 - lambda) * Vx / p.R;
    w_dot = (mu*p.FN*p.R - u_cmd) / p.Jw;
    lambda_dot = -(p.R/Vx_safe)*w_dot + (p.R*w/(Vx_safe^2))*Vx_dot;

    % observer (deviation coordinates)
    y_dev = lambda - p.lambda_star;
    u_dev = u_cmd - p.u_star;
    xhat_dev_dot = p.Ao*xhat_dev + p.Bo*u_dev + p.L*(y_dev - p.Co*xhat_dev);

    dz = [Sx_dot; Vx_dot; lambda_dot; xhat_dev_dot];
end
