%% section 3: linearization, stability, controllability, observability, standard form
clear; clc; close all;

fprintf('=== section 3: analysis of the linearized ABS model ===\n\n');

% vehicle and tire parameters (same as sections 4.1-4.5)
m  = 342;
Jw = 1.13;
R  = 0.33;
g  = 9.81;
FN = m*g;

% friction curve parameters (dry asphalt)
c = [1.2801 23.99 0.52 0.03];

% operating point
lambda_star = 0.2;
Vx_star     = 20;
x_star = [0; Vx_star; lambda_star];   % [Sx; Vx; lambda], Sx* is arbitrary

mu_star = mu_friction(lambda_star, Vx_star, c);
u_star  = mu_star * FN * R * (1 + (1-lambda_star)*Jw/(m*R^2));

fprintf('operating point:\n');
fprintf('  Vx* = %.3f m/s, lambda* = %.3f\n', Vx_star, lambda_star);
fprintf('  mu* = %.4f, u* = %.3f N*m\n', mu_star, u_star);

% friction slopes at the operating point (central differences)
h = 1e-6;
dmu_dlam = (mu_friction(lambda_star+h, Vx_star, c) - mu_friction(lambda_star-h, Vx_star, c))/(2*h);
dmu_dVx  = (mu_friction(lambda_star, Vx_star+h, c) - mu_friction(lambda_star, Vx_star-h, c))/(2*h);
lambda_peak = log(c(1)*c(2)/c(3))/c(2);   % d(mu)/d(lambda) = 0
fprintf('  dmu/dlambda = %.4f, dmu/dVx = %.4f\n', dmu_dlam, dmu_dVx);
fprintf('  friction peak at lambda = %.3f (mu = %.4f at Vx*)\n\n', lambda_peak, mu_friction(lambda_peak, Vx_star, c));

% the operating point holds slip constant, but the vehicle still decelerates
f_star = abs_dynamics(x_star, u_star, m, Jw, R, g, FN, c);
fprintf('f(x*, u*) = [%.4f; %.4f; %.2e]\n', f_star(1), f_star(2), f_star(3));
fprintf('  (lambda_dot = 0, but Vx_dot = -mu*g, so this is not an equilibrium in Vx)\n\n');

% jacobians by central differences
n = 3;
A = zeros(n, n);
for j = 1:n
    dx = zeros(n,1);
    dx(j) = 1e-6 * max(1, abs(x_star(j)));
    A(:,j) = (abs_dynamics(x_star+dx, u_star, m, Jw, R, g, FN, c) - ...
              abs_dynamics(x_star-dx, u_star, m, Jw, R, g, FN, c)) / (2*dx(j));
end
du = 1e-6 * u_star;
B = (abs_dynamics(x_star, u_star+du, m, Jw, R, g, FN, c) - ...
     abs_dynamics(x_star, u_star-du, m, Jw, R, g, FN, c)) / (2*du);
C = [0 0 1];

fprintf('linearized system (x = [Sx; Vx; lambda]):\n');
print_matrix('A', A);
print_matrix('B', B);
print_matrix('C', C);

% stability
ev = sort(eig(A));
fprintf('eigenvalues of A: %.4f, %.4f, %.4f\n', ev(1), ev(2), ev(3));
fprintf('  positive: %d, zero: %d, negative: %d\n', sum(ev > 1e-9), sum(abs(ev) <= 1e-9), sum(ev < -1e-9));

% where the slip instability comes from: split of the diagonal term A(3,3)
%   d(lambda_dot)/d(lambda) = -(FN*R^2/(Vx*Jw) + (1-lambda)*g/Vx)*dmu/dlambda + mu*g/Vx
a33_slope = -(FN*R^2/(Vx_star*Jw) + (1-lambda_star)*g/Vx_star) * dmu_dlam;
a33_decel = mu_star*g/Vx_star;
fprintf('  A(3,3) = %.4f = %.4f (friction slope) + %.4f (deceleration, mu*g/Vx)\n', ...
    A(3,3), a33_slope, a33_decel);

% same term linearized at the friction peak, where dmu/dlambda = 0
x_pk  = [0; Vx_star; lambda_peak];
u_pk  = mu_friction(lambda_peak, Vx_star, c) * FN * R * (1 + (1-lambda_peak)*Jw/(m*R^2));
dl    = [0; 0; 1e-6];
f_pk  = (abs_dynamics(x_pk+dl, u_pk, m, Jw, R, g, FN, c) - ...
         abs_dynamics(x_pk-dl, u_pk, m, Jw, R, g, FN, c)) / (2*dl(3));
fprintf('  A(3,3) at the friction peak (lambda = %.3f) = %.4f\n\n', lambda_peak, f_pk(3));

% controllability and observability
Ctrb = [B, A*B, A^2*B];
Obsv = [C; C*A; C*A^2];
fprintf('controllability matrix [B AB A^2B]:\n');
print_matrix('Ctrb', Ctrb);
fprintf('  rank = %d, singular values = %s\n\n', rank(Ctrb), mat2str(svd(Ctrb).', 3));
fprintf('observability matrix [C; CA; CA^2]:\n');
print_matrix('Obsv', Obsv);
fprintf('  rank = %d, singular values = %s\n', rank(Obsv), mat2str(svd(Obsv).', 3));
nv = null(Obsv);
fprintf('  unobservable direction = [%.4f; %.4f; %.4f] (position Sx)\n\n', abs(nv(1)), abs(nv(2)), abs(nv(3)));

% standard form: reorder states to [Vx; lambda; Sx]
P = [0 1 0;
     0 0 1;
     1 0 0];
Astd = P*A*P';
Bstd = P*B;
Cstd = C*P';
fprintf('standard form, states reordered to [Vx; lambda; Sx]:\n');
print_matrix('P', P);
print_matrix('Astd', Astd);
print_matrix('Bstd', Bstd);
print_matrix('Cstd', Cstd);
fprintf('  observable subsystem does not depend on Sx: max|Astd(1:2,3)| = %.1e, Cstd(3) = %.1e\n\n', ...
    max(abs(Astd(1:2,3))), abs(Cstd(3)));

A11 = Astd(1:2,1:2);
B1  = Bstd(1:2);
fprintf('observable subsystem used in sections 4-5:\n');
print_matrix('A11', A11);
print_matrix('B1', B1);
ev11 = eig(A11);
fprintf('  eigenvalues: %.4f, %.4f\n\n', min(ev11), max(ev11));

% check the matrices and gains typed into the other scripts
Ao_hard = [0.1883 1.4362; 0.3178 2.7380];   % sec41-sec45, sec51-sec53
Bo_hard = [0; 0.0146];
u_star_hard = 725.398;                       % sec51-sec53
K_hard = [294.887 474.404];                  % sec43, sec53
L_hard = [401.871; 22.926];                  % sec43, sec53

fprintf('check of hard-coded values in the other scripts:\n');
fprintf('  max |Ao_hard - A11| = %.2e (largest relative %.2e)\n', ...
    max(abs(Ao_hard(:) - A11(:))), max(abs(Ao_hard(:) - A11(:)) ./ abs(A11(:))));
fprintf('  max |Bo_hard - B1|  = %.2e (relative %.2e)\n', ...
    max(abs(Bo_hard - B1)), abs(Bo_hard(2) - B1(2))/abs(B1(2)));
fprintf('  u*: hard-coded %.3f, derived %.3f\n', u_star_hard, u_star);

% gains: same design rule as sec41/sec42 (ts = 2 s, zeta = 0.9, observer 5x faster)
zeta = 0.9; ts = 2.0; wn = 4/(zeta*ts);
pc = [-zeta*wn + 1i*wn*sqrt(1-zeta^2), -zeta*wn - 1i*wn*sqrt(1-zeta^2)];
K_hc = place(Ao_hard, Bo_hard, pc);
L_hc = place(Ao_hard', [0 1]', 5*pc).';
K_dv = place(A11, B1, pc);
L_dv = place(A11', [0 1]', 5*pc).';
fprintf('  K: typed [%.3f %.3f], from hard-coded Ao [%.3f %.3f], from derived A11 [%.3f %.3f]\n', ...
    K_hard, K_hc, K_dv);
fprintf('  L: typed [%.3f; %.3f], from hard-coded Ao [%.3f; %.3f], from derived A11 [%.3f; %.3f]\n', ...
    L_hard, L_hc, L_dv);

% plotting results
figure('Position', [100 100 1100 420]);

subplot(1,2,1);
lam_grid = linspace(0, 1, 501);
plot(lam_grid, mu_friction(lam_grid, Vx_star, c), 'LineWidth', 2); hold on;
plot(lambda_star, mu_star, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xline(lambda_peak, '--', 'LineWidth', 1.2);
grid on;
xlabel('slip ratio lambda'); ylabel('mu');
title(sprintf('friction curve at Vx = %d m/s', Vx_star));
legend('mu(lambda)', 'operating point', 'peak', 'Location', 'southeast');

subplot(1,2,2);
plot(real(ev), imag(ev), 'x', 'MarkerSize', 12, 'LineWidth', 2); hold on;
xline(0, ':');
xlim([-0.5 3.5]);
grid on;
xlabel('real'); ylabel('imaginary');
title('open-loop eigenvalues of A');

sgtitle('Section 3: Linearization and Open-loop Analysis');

%% local functions
function mu = mu_friction(lambda, Vx, c)
    mu = (c(1)*(1-exp(-c(2)*lambda)) - c(3)*lambda) .* exp(-c(4)*Vx);
end

function xdot = abs_dynamics(x, u, m, Jw, R, g, FN, c)
    % nonlinear quarter-vehicle model, same equations as sec44
    Vx  = x(2);
    lam = x(3);
    mu = mu_friction(lam, Vx, c);
    Vx_dot = -mu * FN / m;
    w = (1 - lam) * Vx / R;
    w_dot = (mu*FN*R - u) / Jw;
    lam_dot = -(R/Vx)*w_dot + (R*w/(Vx^2))*Vx_dot;
    xdot = [Vx; Vx_dot; lam_dot];
end

function print_matrix(name, M)
    fprintf('  %s =\n', name);
    for i = 1:size(M,1)
        fprintf('    '); fprintf('%10.4f', M(i,:)); fprintf('\n');
    end
end
