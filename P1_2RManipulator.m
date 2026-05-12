clc; clear; close all;

%% =====================================================
% GIVEN DATA
% ======================================================
P1 = [0.41122; 0.26359];
P2 = [-0.0282; 0.37783];
x1 = P1(1);  y1 = P1(2);
x2 = P2(1);  y2 = P2(2);
m = (y2 - y1) / (x2 - x1);   % slope
b_line = y1 - m*x1;          % intercept
%% =====================================================
% PATH PLANNING
% ======================================================
% Cubic
% q(t) = a0 + a1*t + a2*t^2 + a3*t^3 
q0  = x1; qf  = x2;
q0d = 0;  qfd = 0;
t0  = 0;  tf  = 10;
Ts = 0.1    %sampling time
A = [1  t0  t0^2  t0^3;   
     0  1   2*t0  3*t0^2;  
     1  tf  tf^2  tf^3;
     0  1   2*tf  3*tf^2];
 
b = [q0; q0d; qf; qfd];

a = inv(A)*b;
a0 = a(1); a1 = a(2); a2 = a(3); a3 = a(4);

N  = tf / Ts;          % 100
t  = (0:N-1)' * Ts;     %100 samples

% X and Y formula
x = a0 + a1*t + a2*t.^2 + a3*t.^3;
y = m*x + b_line;
z = zeros(size(x));
xd  = a1 + 2*a2*t + 3*a3*t.^2;
xdd = 2*a2 + 6*a3*t;
pattern = [x y z];
L1 = 0.25;   
L2 = 0.25;    
k  = [0;0;1];

theta1 = zeros(N,1);
theta2 = zeros(N,1);


%% =====================================================
% Inverse Kinematic
% ======================================================

for i = 1:N
    [theta1(i), theta2(i)] = IK_2R(x(i), y(i), L1, L2);
end
%% =====================================================
% FORWARD KINEMATIC
% ======================================================
x_fk = zeros(N,1);
y_fk = zeros(N,1);
z_fk = zeros(N,1);

for i = 1:N
    R1  = axis_angle_rot(k, theta1(i));
    R12 = axis_angle_rot(k, theta1(i) + theta2(i));

    p1 = R1 * [L1; 0; 0];
    p2 = p1 + R12 * [L2; 0; 0];

    x_fk(i) = p2(1);
    y_fk(i) = p2(2);
    z_fk(i) = p2(3);
end

P_new = [x_fk y_fk z_fk];


%% =====================================================
% VERIFY AND ERROR ANALYSIS
% ======================================================

P_des = [x y z];              % Desired position
P_new = [x_fk y_fk z_fk];     % Position from FK!?

% Error components
ex = x_fk - x;
ey = y_fk - y;
ez = z_fk - z;
err = P_new - P_des;
err_norm = sqrt(ex.^2 + ey.^2 + ez.^2);
max_ex = max(abs(ex));
max_ey = max(abs(ey));
max_ez = max(abs(ez));
max_err_norm = max(err_norm);

fprintf('\n================ VERIFICATION RESULT ================\n');
fprintf('Max error in x        = %.12e\n', max_ex);
fprintf('Max error in y        = %.12e\n', max_ey);
fprintf('Max error in z        = %.12e\n', max_ez);
fprintf('Max position error    = %.12e\n', max_err_norm);

%% =====================================================
% PLOT 1: q, qdot, qddot
% ======================================================
figure;
qtd  = xd / 2; 
qtdd = xdd / 10;
plot(t, x, 'r', 'LineWidth', 1.2); hold on;
plot(t, qtd, 'g', 'LineWidth', 1.2);
plot(t, qtdd, 'b', 'LineWidth', 1.2);
grid on;
xlabel('t (s)');
ylabel('Value');
legend('q', 'qdot/2', 'qddot/10');

%% =====================================================
% PLOT 2: desired path
% ======================================================
figure;
plot(x, y, 'bo-', 'LineWidth', 1); hold on;
plot(x_fk, y_fk, 'r--', 'LineWidth', 1.2);
grid on;
xlabel('X');
ylabel('Y');
legend('Desired path', 'FK path');
axis equal;

%% =====================================================
% PLOT 3: theta1 and theta2
% ======================================================
figure;
plot(t, theta1, 'r', 'LineWidth', 1.5); hold on;
plot(t, theta2, 'b', 'LineWidth', 1.5);
grid on;
xlabel('t (s)');
ylabel('\theta (rad)');
legend('\theta_1', '\theta_2', 'Location', 'northwest');
%% =====================================================
% PLOT 4: ERROR
% ======================================================
figure;
plot(t, ex, 'r', 'LineWidth', 1.5); hold on;
plot(t, ey, 'g', 'LineWidth', 1.5);
plot(t, ez, 'b', 'LineWidth', 1.5);

grid on;
xlabel('t (s)');
ylabel('Position Error');
legend('e_x', 'e_y', 'e_z', 'Location', 'best');
title('Position Error Components');

%% =====================================================
% PLOT 5: ERROR NORM
% ======================================================
figure;
plot(t, err_norm, 'k', 'LineWidth', 1.5);

grid on;
xlabel('t (s)');
ylabel('||e||');
title('Euclidean Position Error');


%% =====================================================
% AXIS-ANGLE FUNCTION
% ======================================================
function R = axis_angle_rot(k, theta)
    k = k / norm(k);

    s_ = sin(theta);
    c_ = cos(theta);
    v_ = 1 - c_;

    R = [k(1)^2*v_ + c_,         k(1)*k(2)*v_ - k(3)*s_,  k(1)*k(3)*v_ + k(2)*s_;
         k(1)*k(2)*v_ + k(3)*s_, k(2)^2*v_ + c_,          k(2)*k(3)*v_ - k(1)*s_;
         k(1)*k(3)*v_ - k(2)*s_, k(2)*k(3)*v_ + k(1)*s_,  k(3)^2*v_ + c_];
end
%% =====================================================
% INVERSE KINEMATIC FUNCTION
% ======================================================
function [th1, th2] = IK_2R(x, y, L1, L2)
    c2 = (x^2 + y^2 - L1^2 - L2^2)/(2*L1*L2);
    c2 = min(max(c2,-1),1);
    s2 = -sqrt(1 - c2^2);   % elbow-down
    th2 = atan2(s2, c2);
    th1 = atan2(y, x) - atan2(L2*s2, L1 + L2*c2);
end
