% <src/P4_1.m>

clc; clear;
R_0 = 1000;             % 初始弹目距离 (m)
lambda_0 = deg2rad(70); % 初始视线角 (rad)
V_M = 600;              % 导弹速度常值 (m/s)
V_r = 300;              % 目标速度常值 (m/s)
gamma_r0 = deg2rad(50); % 目标弹道倾角初值 (rad)
g = 9.81;               % 重力加速度 (m/s^2)
a_r = -20 * g;          % 目标法向加速度常值 (m/s^2)

%%%%%       平行接近法       %%%%%
state_t0 = [R_0 * cos(lambda_0), R_0 * sin(lambda_0), gamma_r0]';
state_m0 = [0, 0, lambda_0 - asin(V_r / V_M * sin(lambda_0 - state_t0(3)))]';
initial_cond = [state_m0; state_t0];
options = odeset('Events', @hitTarget, 'MaxStep', 0.01, 'RelTol', 1e-6, 'AbsTol', 1e-8);
[t, parallel_states, te, ye, ie] = ode45(@(t, state) parallel_dynamics(t, state, a_r, lambda_0, V_r, V_M), [0 20], initial_cond, options);

figure;
subplot(2,2,1);
hold on;
plot(parallel_states(:, 1), parallel_states(:, 2), 'b');
plot(parallel_states(:, 4), parallel_states(:, 5), 'r');
grid on; axis equal;
title('平行接近法','FontSize',12,'Interpreter','none');

% 每隔 50 个时间点绘制导弹与目标之间的视线（虚线）
n = size(parallel_states, 1);
step = 50;
for k = 1:step:n
    xm = parallel_states(k,1); ym = parallel_states(k,2);
    xt = parallel_states(k,4); yt = parallel_states(k,5);
    plot([xm xt], [ym yt], 'k--', 'LineWidth', 0.8);
end

if exist('te','var') && ~isempty(te)
    plot(ye(1,1), ye(1,2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
end

%%%%%       纯追踪       %%%%%
state_t0 = [R_0 * cos(lambda_0), R_0 * sin(lambda_0), gamma_r0]';
state_m0 = [0, 0, lambda_0 - asin(V_r / V_M * sin(lambda_0 - state_t0(3)))]';
initial_cond = [state_m0; state_t0];
options = odeset('Events', @hitTarget, 'MaxStep', 0.01, 'RelTol', 1e-6, 'AbsTol', 1e-8);
[t, pursuit_states, te, ye, ie] = ode45(@(t, state) pursuit_dynamics(t, state, a_r, lambda_0, V_r, V_M), [0 20], initial_cond, options);

subplot(2,2,2);
hold on;
plot(pursuit_states(:, 1), pursuit_states(:, 2), 'b');
plot(pursuit_states(:, 4), pursuit_states(:, 5), 'r');
grid on; axis equal;
title('纯追踪','FontSize',12,'Interpreter','none');

% 每隔 50 个时间点绘制导弹与目标之间的视线（虚线）
n = size(pursuit_states, 1);
step = 50;
for k = 1:step:n
    xm = pursuit_states(k,1); ym = pursuit_states(k,2);
    xt = pursuit_states(k,4); yt = pursuit_states(k,5);
    plot([xm xt], [ym yt], 'k--', 'LineWidth', 0.8);
end

if exist('te','var') && ~isempty(te)
    plot(ye(1,1), ye(1,2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
end

%%%%%       比例导引法       %%%%%
K = 2;                  % 比例系数
state_t0 = [R_0 * cos(lambda_0), R_0 * sin(lambda_0), gamma_r0]';
state_m0 = [0, 0, lambda_0 - asin(V_r / V_M * sin(lambda_0 - state_t0(3)))]';
initial_cond = [state_m0; state_t0];
options = odeset('Events', @hitTarget, 'MaxStep', 0.01, 'RelTol', 1e-6, 'AbsTol', 1e-8);
[t, proportional_states, te, ye, ie] = ode45(@(t, state) proportional_dynamics(t, state, a_r, lambda_0, V_r, V_M, K), [0 20], initial_cond, options);

subplot(2,2,3);
hold on;
plot(proportional_states(:, 1), proportional_states(:, 2), 'b');
plot(proportional_states(:, 4), proportional_states(:, 5), 'r');
grid on; axis equal;
title('比例导引法','FontSize',12,'Interpreter','none');

% 每隔 50 个时间点绘制导弹与目标之间的视线（虚线）
n = size(proportional_states, 1);
step = 50;
for k = 1:step:n
    xm = proportional_states(k,1); ym = proportional_states(k,2);
    xt = proportional_states(k,4); yt = proportional_states(k,5);
    plot([xm xt], [ym yt], 'k--', 'LineWidth', 0.8);
end

if exist('te','var') && ~isempty(te)
    plot(ye(1,1), ye(1,2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
end
function dstate_dt = pursuit_dynamics(~, state, a_r, lambda_0, V_r, V_M)
    target_dstate = [V_r * cos(state(6)), V_r * sin(state(6)), a_r / V_r]';
    yt = state(5); ym = state(2); xt = state(4); xm = state(1); gamma_t = state(6); gamma_m = state(3);
    dyt_dt = V_r * sin(gamma_t); dym_dt = V_M * sin(gamma_m); dxt_dt = V_r * cos(gamma_t); dxm_dt = V_M * cos(gamma_m);
    z = (yt - ym) / (xt - xm);
    dlambda_dt = 1 / (1 + z^2) * ((dyt_dt - dym_dt) / (xt - xm) - (dxt_dt - dxm_dt) * (yt - ym) / (xt - xm)^2);
    missile_dstate = [V_M * cos(gamma_m), V_M * sin(gamma_m), dlambda_dt]';
    dstate_dt = [missile_dstate; target_dstate];
end

function dstate_dt = proportional_dynamics(~, state, a_r, lambda_0, V_r, V_M, K)
    target_dstate = [V_r * cos(state(6)), V_r * sin(state(6)), a_r / V_r]';
    yt = state(5); ym = state(2); xt = state(4); xm = state(1); gamma_t = state(6); gamma_m = state(3);
    dyt_dt = V_r * sin(gamma_t); dym_dt = V_M * sin(gamma_m); dxt_dt = V_r * cos(gamma_t); dxm_dt = V_M * cos(gamma_m);
    z = (yt - ym) / (xt - xm);
    dlambda_dt = 1 / (1 + z^2) * ((dyt_dt - dym_dt) / (xt - xm) - (dxt_dt - dxm_dt) * (yt - ym) / (xt - xm)^2);
    missile_dstate = [V_M * cos(gamma_m), V_M * sin(gamma_m), K * dlambda_dt]';
    dstate_dt = [missile_dstate; target_dstate];
end

function dstate_dt = parallel_dynamics(~, state, a_r, lambda_0, V_r, V_M)
    target_dstate = [V_r * cos(state(6)), V_r * sin(state(6)), a_r / V_r]';
    eta_t = lambda_0 - state(6);
    dgamma_dt = V_r / V_M * cos(eta_t) * a_r / V_r / sqrt(1 - (V_r / V_M * sin(eta_t))^2);
    missile_dstate = [V_M * cos(state(3)), V_M * sin(state(3)), dgamma_dt]';
    dstate_dt = [missile_dstate; target_dstate];
end


function [value, isterminal, direction] = hitTarget(~, state)
    x_m = state(1);
    y_m = state(2);
    x_t = state(4);
    y_t = state(5);
    
    distance = sqrt((x_m - x_t)^2 + (y_m - y_t)^2);
    value = distance - 5; % 当距离小于5米时触发事件
    isterminal = 1;       % 停止仿真
    direction = 0;        % 检测任意方向的零点
end