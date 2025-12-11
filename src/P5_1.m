% <src/P5.1.m>

clc; clear;
m_0 = 2022;                     % 导弹初始质量
m_f = 347.9;                    % 导弹被动段质量
P_1 = 40159.35;                 % 一级推力
tb_1= 5;                        % 一级工作时间
mdot_1 = 219.45;                % 一级质量流量
P_2 = 18159;                    % 二级推力
tb_2 = 25.82;                   % 二级工作时间
mdot_2 = 22.33;                 % 二级质量流量
S = 1.94;                       % 参考面积
V_M0 = 472.12;                  % 导弹初始速度
gamma_M0 = deg2rad(30);         % 导弹初始弹道倾角

data.M_cy = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5];
data.Cy_slope = [0.0337, 0.0324, 0.030, 0.0274, 0.025, 0.0236, 0.0233];

data.M_cx = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0];
data.Alpha_cx = [0.0, 2.0, 4.0, 6.0, 8.0];
data.Cx_mat = [
    0.043,  0.046,  0.054,  0.067,  0.084;   % M=1.5
    0.037,  0.0395, 0.047,  0.0585, 0.0745;  % M=2.0
    0.0317, 0.0335, 0.04,   0.0505, 0.0645;  % M=2.5
    0.027,  0.029,  0.034,  0.0435, 0.056;   % M=3.0
    0.023,  0.025,  0.0295, 0.037,  0.0485;  % M=3.5
    0.0205, 0.0225, 0.026,  0.0325, 0.042    % M=4.0
];

V_T0 = 300;                     % 目标速度恒定
R_T0 = 30e3;                    % 弹目初始距离

%%%%%       三点法        %%%%%
lambda_0 = deg2rad(30);
missile_cond0 = [0, 0, V_M0, m_0, lambda_0]';
target_cond0 = [R_T0 * cos(lambda_0), R_T0 * sin(lambda_0)]';
initial_cond = [missile_cond0; target_cond0];
options = odeset('Events', @hitTarget, 'MaxStep', 0.05, 'RelTol', 1e-5);
[t, states] = ode45(@(t, state) sightDynamics(t, state, V_T0, S, data), [0, 40], initial_cond, options);

%% =================== 动态可视化部分 ===================
figure('Color', 'w', 'Name', '导弹拦截仿真动画');
hold on; grid on; axis equal;
xlabel('距离 Range (m)'); ylabel('高度 Altitude (m)');

% 1. 绘制静态背景轨迹（浅色，用于参照）
plot(states(:, 1), states(:, 2), 'b--', 'LineWidth', 0.5, 'DisplayName', '导弹预设轨迹');
plot(states(:, 6), states(:, 7), 'r--', 'LineWidth', 0.5, 'DisplayName', '目标预设轨迹');

% 2. 初始化动态对象
% 导弹：蓝色三角形
h_missile = plot(states(1, 1), states(1, 2), 'b^', 'MarkerFaceColor', 'b', 'MarkerSize', 8, 'DisplayName', '导弹');
% 目标：红色圆形
h_target  = plot(states(1, 6), states(1, 7), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8, 'DisplayName', '目标');
% 视线：黑色虚线
h_los     = plot([states(1,1), states(1,6)], [states(1,2), states(1,7)], 'k--', 'LineWidth', 1, 'DisplayName', '视线');
h_ground  = plot([0, states(1,6)], [0, states(1,7)], 'k--', 'LineWidth', 1, 'DisplayName', '观测站视线');
% 轨迹拖尾（实线）
h_trail_m = plot(states(1,1), states(1,2), 'b-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
h_trail_t = plot(states(1,6), states(1,7), 'r-', 'LineWidth', 1.5, 'HandleVisibility', 'off');

legend('show', 'Location', 'best');

% 3. 动画循环
nPoints = length(t);
% 步长控制：如果点太多，为了动画流畅，跳过一些点
step_size = max(1, floor(nPoints / 300)); 

for k = 1:step_size:nPoints
    % 获取当前坐标
    xm = states(k, 1); ym = states(k, 2);
    xt = states(k, 6); yt = states(k, 7);
    
    % 更新标记位置
    set(h_missile, 'XData', xm, 'YData', ym);
    set(h_target,  'XData', xt, 'YData', yt);
    
    % 更新视线 (连接导弹和目标)
    set(h_los, 'XData', [xm, xt], 'YData', [ym, yt]);
    set(h_ground, 'XData', [0, xt], 'YData', [0, yt]);
    
    % 更新拖尾轨迹 (从开始到当前)
    set(h_trail_m, 'XData', states(1:k, 1), 'YData', states(1:k, 2));
    set(h_trail_t, 'XData', states(1:k, 6), 'YData', states(1:k, 7));
    
    % 计算实时距离
    dist = sqrt((xm - xt)^2 + (ym - yt)^2);
    
    % 更新标题
    title(sprintf('Time: %.2f s | Distance: %.2f m | Altitude: %.0f m', t(k), dist, ym));
    
    % 强制刷新绘图
    drawnow limitrate; 
    
    % 如果想看慢一点，可以取消下面这行的注释
    pause(0.01); 
end

% 确保显示最后一帧（命中点）
k = nPoints;
set(h_missile, 'XData', states(k,1), 'YData', states(k,2));
set(h_target,  'XData', states(k,6), 'YData', states(k,7));
set(h_los,     'XData', [states(k,1), states(k,6)], 'YData', [states(k,2), states(k,7)]);
dist = sqrt((states(k,1)-states(k,6))^2 + (states(k,2)-states(k,7))^2);
min_dist = min(sqrt((states(:,1)-states(:,6)).^2 + (states(:,2)-states(:,7)).^2));
title(sprintf('FINAL RESULT - Time: %.2f s | Miss Distance: %.2f m | Min Distance: %.2f', t(k), dist, min_dist));

function dstate_dt = sightDynamics(t, state, V_T0, S, data)
    xm = state(1);
    ym = state(2);
    vm = state(3);
    mm = state(4);
    gamma_m = state(5);
    xt = state(6);
    yt = state(7);
    
    target_dstate = [-V_T0, 0]';

    gamma_t = deg2rad(180); lambda = atan2(yt , xt);
    [P, mdot] = propeller(t);
    drt_dt = V_T0 * cos(gamma_t - lambda);
    drm_dt = vm * cos(gamma_m - lambda);
    rt = norm([xt; yt]);
    dlambda_dt = V_T0 * sin(gamma_t - lambda) / rt;
    ddlambda_ddt = -2 * drt_dt * dlambda_dt / rt;
    dgamma_dt = (norm([xm; ym]) * ddlambda_ddt + 2 * drm_dt * dlambda_dt) / (vm * cos(gamma_m - lambda));
    rho = rho_(ym); M = vm / (20.05 * sqrt(temp(ym)));
    alpha = (mm * vm * dgamma_dt + mm * 9.81 * cos(gamma_m)) ...
        / (P + 0.5 * rho * vm^2 * S * rad2deg(interp1(data.M_cy, data.Cy_slope, M, 'linear', 'extrap')));
    drag = 0.5 * rho * vm^2 * S * interp2(data.Alpha_cx, data.M_cx, data.Cx_mat, ...
                 rad2deg(alpha), M, 'linear', 0.04);
    
    dx_dt = vm * cos(gamma_m);
    dy_dt = vm * sin(gamma_m);
    dv_dt = (P * cos(alpha) - drag - mm * 9.81 * sin(gamma_m)) / mm;
    dm_dt = -mdot;

    missile_dstate = [dx_dt, dy_dt, dv_dt, dm_dt, dgamma_dt]';
    dstate_dt = [missile_dstate; target_dstate];
end

function [P, mdot] = propeller(t)
    if t <= 5
        mdot = 219.45; P = 40159.35;
    elseif t <= 5 + 25.82
        mdot = 22.33; P = 18159;
    else
        mdot = 0; P = 0;
    end
end
function [value, isterminal, direction] = hitTarget(~, state)
    x_m = state(1);
    y_m = state(2);
    x_t = state(6);
    y_t = state(7);
    
    distance = sqrt((x_m - x_t)^2 + (y_m - y_t)^2);
    value = distance - 5; % 当距离小于5米时触发事件
    isterminal = 1;       % 停止仿真
    direction = 0;        % 检测任意方向的零点
end
function rho = rho_(h)                                           % 大气密度模型
    if h < 11000
        rho = 1.225 * (1 - h / 44330.8)^4.25588;
    else
        rho = 0.37204 * exp(( - h + 11000) / 6341.6);
    end
end
function T = temp(h)                                            % 温度模型
    if h < 11000
        T = 288.15 - 0.0065 * h;
    else
        T = 216.65;
    end
end