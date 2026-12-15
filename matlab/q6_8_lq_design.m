%% Q6 - DLQR
run('q1_discretization.m');
close all;

t = 0:Ts:4.5;
fig_dir = fullfile('..', 'report', 'figures');

% Sweep 1: Vary R + Q const.
Q = Cd' * Cd; % Q = diag(0, 0, 6.25)
R_values = [0.0005 0.001 0.01 0.1];

fprintf('\n--- Sweep 1: Varying R ---\n');
figure;
hold on;
for R = R_values
    K = dlqr(Phi, Gamma, Q, R);
    Kr = 1 / (Cd * ((eye(3) - (Phi - Gamma*K)) \ Gamma));
    sys_cl = ss(Phi - Gamma*K, Gamma*Kr, Cd, Dd, Ts);
    y = step(sys_cl, t);
    stairs(t, y, 'DisplayName', ['R = ' num2str(R)]);
    
    info = stepinfo(y, t, 1, 'SettlingTimeThreshold', 0.01);
    fprintf('R = %-6g | OS = %5.2f%% | Ts(1%%) = %4.2fs | u0 = %6.2f\n', ...
        R, info.Overshoot, info.SettlingTime, Kr);
end
legend('Location', 'southeast');
grid on;
xlabel('Time (s)');
ylabel('Output');

% Sweep 2: Fix (q3, R) and vary q2
q3 = 6.25;
R = 0.0005;
q2_values = [0 0.1 0.3 1 5];

fprintf('\n--- Sweep 2: Varying q2 ---\n');
figure;
hold on;
for q2 = q2_values
    Q = diag([0 q2 q3]);
    K = dlqr(Phi, Gamma, Q, R);
    Kr = 1 / (Cd * ((eye(3) - (Phi - Gamma*K)) \ Gamma));
    sys_cl = ss(Phi - Gamma*K, Gamma*Kr, Cd, Dd, Ts);
    y = step(sys_cl, t);
    stairs(t, y, 'DisplayName', ['q2 = ' num2str(q2)]);
    
    info = stepinfo(y, t, 1, 'SettlingTimeThreshold', 0.01);
    fprintf('q2 = %-5g | OS = %5.2f%% | Ts(1%%) = %4.2fs | u0 = %6.2f\n', ...
        q2, info.Overshoot, info.SettlingTime, Kr);
end
legend('Location', 'southeast');
grid on;
xlabel('Time (s)');
ylabel('Output');

% Sweep 3: Fix (q2, q3, R) and vary q1
q2 = 0.1;
q3 = 6.25;
R = 0.0005;
q1_values = [0 0.005 0.02 0.1];

fprintf('\n--- Sweep 3: Varying q1 ---\n');
figure;
hold on;
for q1 = q1_values
    Q = diag([q1 q2 q3]);
    K = dlqr(Phi, Gamma, Q, R);
    Kr = 1 / (Cd * ((eye(3) - (Phi - Gamma*K)) \ Gamma));
    sys_cl = ss(Phi - Gamma*K, Gamma*Kr, Cd, Dd, Ts);
    y = step(sys_cl, t);
    stairs(t, y, 'DisplayName', ['q1 = ' num2str(q1)]);
    
    info = stepinfo(y, t, 1, 'SettlingTimeThreshold', 0.01);
    fprintf('q1 = %-5g | OS = %5.2f%% | Ts(1%%) = %4.2fs | u0 = %6.2f\n', ...
        q1, info.Overshoot, info.SettlingTime, Kr);
end
legend('Location', 'southeast');
grid on;
xlabel('Time (s)');
ylabel('Output');

% Selected controller 
[K_q6, ~, poles_q6] = dlqr(Phi, Gamma, diag([0 0.1 6.25]), 0.0005);
Kr_q6 = 1 / (Cd * ((eye(3) - (Phi - Gamma*K_q6)) \ Gamma));
fprintf('\n--- Q6 Controller ---\n');
fprintf('K_q6  = [%.4f  %.4f  %.4f],  Kr_q6 = %.4f\n', K_q6, Kr_q6);
disp('poles_q6 ='); disp(poles_q6.');

%% Q7 - Full control sigals

% Q6 input signal
y_q6 = step(ss(Phi - Gamma*K_q6, Gamma*Kr_q6, Cd, Dd, Ts), t);
u_q6 = step(ss(Phi - Gamma*K_q6, Gamma*Kr_q6, -K_q6, Kr_q6, Ts), t);

figure;
hold on;
stairs(t, u_q6);
yline(20, '--r');
yline(-20, '--r');
grid on;
xlabel('Time (s)');
ylabel('Control input u[k]');

% Retune R
Q_test = diag([0 0.1 6.25]);
R_values = [0.0005 0.001 0.002 0.005];

fprintf('\n--- Tuning R ---\n');
for R = R_values
    K = dlqr(Phi, Gamma, Q_test, R);
    Kr = 1 / (Cd * ((eye(3) - (Phi - Gamma*K)) \ Gamma));
    y = step(ss(Phi - Gamma*K, Gamma*Kr, Cd, Dd, Ts), t);
    u = step(ss(Phi - Gamma*K, Gamma*Kr, -K, Kr, Ts), t);
    info = stepinfo(y, t, 1, 'SettlingTimeThreshold', 0.01);

    fprintf('R = %-6g | OS = %5.2f%% | Ts(1%%) = %4.2fs | max|u| = %6.2f\n', ...
        R, info.Overshoot, info.SettlingTime, max(abs(u)));
end

% Retune q2
R_selected = 0.002;
q2_values = [0.1 0.3 1 5];

fprintf('\n--- Tuning q2 ---\n');
for q2 = q2_values
    Q_test = diag([0 q2 6.25]);
    K = dlqr(Phi, Gamma, Q_test, R_selected);
    Kr = 1 / (Cd * ((eye(3) - (Phi - Gamma*K)) \ Gamma));
    y = step(ss(Phi - Gamma*K, Gamma*Kr, Cd, Dd, Ts), t);
    u = step(ss(Phi - Gamma*K, Gamma*Kr, -K, Kr, Ts), t);
    info = stepinfo(y, t, 1, 'SettlingTimeThreshold', 0.01);

    fprintf('q2 = %-5g | OS = %5.2f%% | Ts(1%%) = %4.2fs | max|u| = %6.2f\n', ...
        q2, info.Overshoot, info.SettlingTime, max(abs(u)));
end

% Final input signal
q2_final = 0.3;
R_final = 0.002;
Q_final = diag([0 q2_final 6.25]);

[K_final, ~, poles_final] = dlqr(Phi, Gamma, Q_final, R_final);
Kr_final = 1 / (Cd * ((eye(3) - (Phi - Gamma*K_final)) \ Gamma));
fprintf('\n--- Q7 Controller ---\n');
fprintf('K_q7  = [%.4f  %.4f  %.4f],  Kr_q7 = %.4f\n', K_final, Kr_final);
disp('poles_q7 ='); disp(poles_final.');

y_final = step(ss(Phi - Gamma*K_final, Gamma*Kr_final, Cd, Dd, Ts), t);
u_final = step(ss(Phi - Gamma*K_final, Gamma*Kr_final, -K_final, Kr_final, Ts), t);

figure;
hold on;
stairs(t, y_q6, 'DisplayName', 'Q6 unconstrained');
stairs(t, y_final, 'DisplayName', 'Q7 retuned (q2 = 0.3, R = 0.002)');
legend('Location', 'southeast');
grid on;
xlabel('Time (s)');
ylabel('Output');

figure;
hold on;
stairs(t, u_final);
yline(20, '--r');
yline(-20, '--r');
grid on;
xlabel('Time (s)');
ylabel('Control input u[k]');
