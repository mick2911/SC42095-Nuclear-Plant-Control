%% DLQR - Q6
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
title('Varying R');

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
title('Varying q2');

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
title('Varying q1');

% Selected controller 
[K_q6, ~, poles_q6] = dlqr(Phi, Gamma, diag([0 0.1 6.25]), 0.0005);
Kr_q6 = 1 / (Cd * ((eye(3) - (Phi - Gamma*K_q6)) \ Gamma));

