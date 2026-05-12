P1 = [1.5; 0; 1];
P2 = [-1; 1; 1.5];

x1 = P1(1); y1 = P1(2); z1 = P1(3);
x2 = P2(1); y2 = P2(2); z2 = P2(3);

%% =====================================================
% PATH PLANNING
%% =====================================================

% Quintic polynomial for X
q0  = x1; 
qf  = x2;

q0d = 0;  qfd = 0;
q0dd = 0; qfdd = 0;

t0  = 0;  
tf  = 10;

Ts = 0.1;

A = [1 t0 t0^2 t0^3 t0^4 t0^5;
     0 1 2*t0 3*t0^2 4*t0^3 5*t0^4;
     0 0 2 6*t0 12*t0^2 20*t0^3;
     1 tf tf^2 tf^3 tf^4 tf^5;
     0 1 2*tf 3*tf^2 4*tf^3 5*tf^4;
     0 0 2 6*tf 12*tf^2 20*tf^3];

b = [q0; q0d; q0dd; qf; qfd; qfdd];

a = inv(A)*b;
disp(a)

a0=a(1); a1=a(2); a2=a(3);
a3=a(4); a4=a(5); a5=a(6);

N  = tf / Ts;
t  = (0:N-1)' * Ts;

% X trajectory
x = a0 + a1*t + a2*t.^2 + a3*t.^3 + a4*t.^4 + a5*t.^5;
fprintf('X(t) = %.6f + %.6f t + %.6f t^2 + %.6f t^3 + %.6f t^4 + %.6f t^5\n',...
a0,a1,a2,a3,a4,a5);
% Line interpolation for Y,Z
y = y1 + (y2-y1)/(x2-x1)*(x-x1);

ky = (y2-y1)/(x2-x1);

fprintf('Y(t) = %.6f + %.6f (X(t) - %.6f)\n',y1,ky,x1);
z = z1 + (z2-z1)/(x2-x1)*(x-x1);

kz = (z2-z1)/(x2-x1);

fprintf('Z(t) = %.6f + %.6f (X(t) - %.6f)\n',z1,kz,x1);
disp('P(t) = [X(t)  Y(t)  Z(t)]')
pattern = [x y z];

L1 = 1;
L2 = 1;
L3 = 1;

theta1 = zeros(N,1);
theta2 = zeros(N,1);
theta3 = zeros(N,1);

% INVERSE KINEMATICS

for i = 1:N
    X = x(i);
    Y = y(i);
    Z = z(i);

    % radial distance
    r = sqrt(X^2 + Y^2);

    % height relative to shoulder
    z0 = Z - L1;

    % theta1
    if X >= 0
        theta1(i) = atan(Y / X);
    else
        theta1(i) = atan(Y / X) + pi;
    end

    % cosine of theta3
    c3 = (r^2 + z0^2 - L2^2 - L3^2) / (2*L2*L3);

    % numerical protection
    c3 = min(max(c3,-1),1);

    % choose elbow configuration
    s3 = sqrt(max(0,1 - c3^2));     % elbow-up

    % theta3
    theta3(i) = atan2(s3,c3);

    % theta2
    theta2(i) = atan2(z0,r) - atan2(L3*s3 , L2 + L3*c3);

end

% FORWARD KINEMATICS

x_fk = zeros(N,1);
y_fk = zeros(N,1);
z_fk = zeros(N,1);

for i = 1:N

    th1 = theta1(i);
    th2 = theta2(i);
    th3 = theta3(i);

    c1 = cos(th1); s1 = sin(th1);
    c2 = cos(th2); s2 = sin(th2);
    c3 = cos(th3); s3 = sin(th3);

    A1 = [c1,  0,  s1, 0;
          s1,  0, -c1, 0;
           0,  1,   0, L1;
           0,  0,   0, 1];

    A2 = [c2, -s2,  0, L2*c2;
          s2,  c2,  0, L2*s2;
           0,   0,  1, 0;
           0,   0,  0, 1];

    A3 = [c3, -s3,  0, L3*c3;
          s3,  c3,  0, L3*s3;
           0,   0,  1, 0;
           0,   0,  0, 1];

    A = A1 * A2 * A3;

    x_fk(i) = A(1,4);
    y_fk(i) = A(2,4);
    z_fk(i) = A(3,4);
end

% COMPUTE VELOCITY & ACCELERATION (CHỈ QUINTIC)
xd  = a1 + 2*a2*t + 3*a3*t.^2 + 4*a4*t.^3 + 5*a5*t.^4;
xdd = 2*a2 + 6*a3*t + 12*a4*t.^2 + 20*a5*t.^3;

% PLOT 1: X, Xdot, Xddot VÀ THETA
figure('Name', 'Quintic Trajectory & Joint Angles', 'Position', [100, 100, 1000, 400]);

% Quỹ đạo X, Vận tốc, Gia tốc
subplot(1, 2, 1);
plot(t, x, 'r-', 'LineWidth', 1.5); hold on;
plot(t, xd/5, 'g-', 'LineWidth', 1.5);   
plot(t, xdd/20, 'b-', 'LineWidth', 1.5); 

grid on;
xlabel('Time t (s)'); ylabel('Value');
legend('X', 'Xdot / 5', 'Xddot / 20');
title('Quintic Path for X');

% Góc khớp Theta 
subplot(1, 2, 2);
plot(t, theta1, 'r-', 'LineWidth', 1.5); hold on;
plot(t, theta2, 'b-', 'LineWidth', 1.5);
plot(t, theta3, 'k-', 'LineWidth', 1.5);

grid on;
xlabel('Time t (s)'); ylabel('\theta (rad)');
legend('\theta_1', '\theta_2', '\theta_3');
title('Joint Angles');

% PLOT 2: VERIFY PATH 3D
figure('Name', 'Verify 3D Path');
plot3(x, y, z, 'b-', 'LineWidth', 1.5); hold on; 
plot3(x_fk, y_fk, z_fk, 'r.', 'MarkerSize', 10); 

grid on;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
legend('Desired Path', 'FK Path');
title('Verify End-Effector Path in 3D');
view(3);

% Error components
ex = x - x_fk;
ey = y - y_fk;
ez = z - z_fk;
e_pos = sqrt(ex.^2 + ey.^2 + ez.^2);
max_ex = max(abs(ex));
max_ey = max(abs(ey));
max_ez = max(abs(ez));
max_e  = max(e_pos);

fprintf('\n================ POSITION ERROR REPORT ================\n');
fprintf('Max |ex|        = %.12e m\n', max_ex);
fprintf('Max |ey|        = %.12e m\n', max_ey);
fprintf('Max |ez|        = %.12e m\n', max_ez);
fprintf('Max position error  = %.12e m\n', max_e);
fprintf('========================================================\n');

