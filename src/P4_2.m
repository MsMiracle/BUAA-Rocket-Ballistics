% <src/P4_2.m>

clc; clear;
V_T = 300;                  % 目标速度为常数
H_T0 = 1e4;                 % 目标初始高度 (m)
gamma_T0 = deg2rad(180);    % 目标初始弹道倾角 (rad)
gamma_M0 = deg2rad(90 - acos(10 / 11));     
V_M = 600;                  % 导弹速度为常数
R_T0 = 11e3;                % 导弹初始距离
lambda_0 = deg2rad(90 - acos(10 / 11));

%%%%%       无机动       %%%%%
target_cond0 = [R_T0 * cos(lambda_0), R_T0 * sin(lambda_0), gamma_T0]';
missile_cond0 = [0, 0, gamma_M0]';
initial_cond = [missile_cond0; target_cond0];

options = odeset('Events', @hitTarget, 'MaxStep', 0.01, 'RelTol', 1e-6, 'AbsTol', 1e-8);
[t, states] = ode45(@(t, state) horTargetDynamics(t, state, V_T, V_M, gamma_T0), [0, 30], initial_cond, options);

figure;
subplot(1,2,1);
hold on; axis equal;
plot(states(:,1), states(:,2),'b');
plot(states(:,4), states(:,5),'r');
grid on;
title('无机动','FontSize',12,'Interpreter','none');
% draw sightlines every 50 samples
n = size(states, 1);
step = 500;
for k = 1:step:n
    xm = 0; ym = 0;
    xt = states(k,4); yt = states(k,5);
    plot([xm xt], [ym yt], 'k--', 'LineWidth', 0.8);
end

%%%%%       圆周机动       %%%%%
a_t = 3 * 9.81;
target_cond0 = [R_T0 * cos(lambda_0), R_T0 * sin(lambda_0), gamma_T0]';
missile_cond0 = [0, 0, gamma_M0]';
initial_cond = [missile_cond0; target_cond0];

options = odeset('Events', @hitTarget, 'MaxStep', 0.01, 'RelTol', 1e-6, 'AbsTol', 1e-8);
[t, act_states] = ode45(@(t, state) actTargetDynamics(t, state, V_T, V_M, gamma_T0, a_t), [0, 30], initial_cond, options);

subplot(1,2,2);
hold on; axis equal;
plot(act_states(:,1), act_states(:,2),'b');
plot(act_states(:,4), act_states(:,5),'r');
grid on;
title('圆周机动','FontSize',12,'Interpreter','none');
% draw sightlines every 50 samples
n = size(act_states, 1);
step = 500;
for k = 1:step:n
    xm = 0; ym = 0;
    xt = act_states(k,4); yt = act_states(k,5);
    plot([xm xt], [ym yt], 'k--', 'LineWidth', 0.8);
end

function dstate_dt = horTargetDynamics(~, state, V_T, V_M, gamma_T0)
    target_dstate = [V_T * cos(gamma_T0), V_T * sin(gamma_T0), 0]';
    x_t = state(4); y_t = state(5); gamma_t = state(6);
    x_m = state(1); y_m = state(2); gamma_m = state(3);
    rt = norm([x_t; y_t]);
    lambda = atan2(y_t , x_t);
    drm_dt = V_M * cos(gamma_m - lambda);
    drt_dt = V_T * cos(gamma_t - lambda);
    dlambda_dt = V_T * sin(gamma_t - lambda) / rt;
    ddlambda_ddt = -2 * drt_dt * dlambda_dt / rt;

    dgamma_dt = (norm([x_m; y_m]) * ddlambda_ddt + 2 * drm_dt * dlambda_dt) / (V_M * cos(gamma_m - lambda));
    missile_dstate = [V_M * cos(state(3)), V_M * sin(state(3)), dgamma_dt]';
    dstate_dt = [missile_dstate; target_dstate];
end

function dstate_dt = actTargetDynamics(~, state, V_T, V_M, gamma_T0, a_t)
    x_t = state(4); y_t = state(5); gamma_t = state(6);
    x_m = state(1); y_m = state(2); gamma_m = state(3);
    target_dstate = [V_T * cos(gamma_t), V_T * sin(gamma_t), a_t / V_T]';
    rt = norm([x_t; y_t]);
    lambda = atan2(y_t , x_t);
    a_T_perp = a_t * cos(gamma_t - lambda);
    drm_dt = V_M * cos(gamma_m - lambda);
    drt_dt = V_T * cos(gamma_t - lambda);
    dlambda_dt = V_T * sin(gamma_t - lambda) / rt;
    ddlambda_ddt = (a_T_perp - 2 * drt_dt * dlambda_dt) / rt;

    dgamma_dt = (norm([x_m; y_m]) * ddlambda_ddt + 2 * drm_dt * dlambda_dt) / (V_M * cos(gamma_m - lambda));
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