% <src/P6_1.m>

clc; clear; close all;
M_0 = 362;                          % 导弹初始质量
M_f = 235;                          % 导弹被动段质量
propeller.P_1 = 41328;                        % 一级推力
propeller.tb_1 = 2.61;                        % 一级工作时间
propeller.mdot_1 = 18.077;                    % 一级秒流量
propeller.P_2 = 12495;                        % 二级推力
propeller.tb_2 = 14.73;                       % 二级工作时间
propeller.mdot_2 = 5.4311;                    % 二级秒流量
geometry.d = 0.254;                          % 参考长度
geometry.S = 0.05067;                        % 参考面积
K = 2;                              % 比例导引系数

% ================= 气动数据定义 =================
data.Mach = [0.7, 0.9, 0.95, 1.1, 1.3, 1.5, 1.8, 2.0, 2.25, 2.5, 2.75, 3.0];

data.Cy_alpha = [0.43868, 0.54084, 0.54127, 0.51827, 0.42827, 0.37827, ...
                 0.32254, 0.29827, 0.28127, 0.26177, 0.24827, 0.22845];
data.Cy_delta = [0.2166, 0.2313, 0.2435, 0.2524, 0.2500, 0.2025, ...
                 0.1496, 0.1250, 0.1130, 0.1040, 0.0960, 0.0907];

data.mz_alpha = [-0.2852, -0.0741, -0.1036, -0.2936, -0.5036, -0.6836, ...
                 -0.6820, -0.5816, -0.5386, -0.4886, -0.4446, -0.3816];

data.mz_delta = [0.4466, 0.5480, 0.6083, 0.4944, 0.3870, 0.3800, ...
                 0.4094, 0.3750, 0.2920, 0.2300, 0.1700, 0.1257];

data.Cx = [0.3463, 0.4045, 0.4630, 0.7350, 0.7320, 0.6840, ...
           0.6370, 0.6000, 0.5600, 0.5280, 0.5050, 0.4828];

           
% ================= 初始状态定义 =================
missile_cond0 = [0, 0, 0.7 * MachVel(6000), 0, M_0]';           % [x, y, v, chi, m]
target_cond0 = [10.2e3, 0, 300, deg2rad(180)]';                   % [x, y, v, chi]
initial_cond = [missile_cond0; target_cond0];
options = odeset('Events', @hitTarget, 'MaxStep', 5e-2);
[t, states] = ode45(@(t, state) overallDynamics(t, state, propeller, geometry, data, K), [0, 50], initial_cond, options);

figure;
subplot(2, 3, 1);
plot(states(:, 1), states(:, 2), 'b'); grid on; hold on;
plot(states(:, 6), states(:, 7), 'r'); title("Missile & Target Ballistics");

n = size(states, 1); alpha = zeros(n); delta = zeros(n);
for i = 1 : 1 : n
    [alpha(i), delta(i)] = postProcess(t(i), states(i, :), propeller, geometry, data, K);
end
subplot(2, 3, 2);
plot(t, alpha, 'k--'); grid on; title("Alpha vs time")
subplot(2, 3, 3);
plot(t, delta, 'k--'); grid on; title("Delta vs time")
subplot(2, 3, 4);
plot(t, states(:, 3), 'k--'); grid on; title('Missile Velocity vs time')
subplot(2,3,5);
plot(t, sqrt((states(:,1) - states(:,6)).^2 + (states(:,2) - states(:,7)).^2)); grid on; title('Missile & target range');
printf("最大命中初始距离约为10.2km");       % 很奇怪，明明11km以上还有距离，但是末段直接飞了

function dstate_dt = overallDynamics(t, state, propeller, geometry, data, K)
    if t <= propeller.tb_1
        dstate_dt = stage1Dynamics(t, state, propeller, geometry, data, K);
    else
        dstate_dt = stage2Dynamics(t, state, propeller, geometry, data, K);
    end
end

function dstate_dt = stage1Dynamics(t, state, propeller, geometry, data, K)
    xm = state(1); ym = state(2); vm = state(3); chim = state(4); mm = state(5);
    xt = state(6); yt = state(7); vt = state(8); chit = state(9);

    target_dstate = [vt * cos(chit), vt * sin(chit), 0, 0]';

    [P, mdot] = propellerState(t, propeller);
    dx_dt = vm * cos(chim); dy_dt = vm * sin(chim); dm_dt = -mdot; dchi_dt = 0;
    
    Mach = vm / MachVel(ym); rho = rho_(ym);
    Cy_alpha = interp1(data.Mach, data.Cy_alpha, Mach, 'linear', 'extrap');
    Cy_delta = interp1(data.Mach, data.Cy_delta, Mach, 'linear', 'extrap');
    mz_alpha = interp1(data.Mach, data.mz_alpha, Mach, 'linear', 'extrap');
    mz_delta = interp1(data.Mach, data.mz_delta, Mach, 'linear', 'extrap');
    Cx = interp1(data.Mach, data.Cx, Mach, 'linear', 'extrap');
    alpha = 2 * mm * 9.81 / (rho * vm^2 * geometry.S * (Cy_alpha - Cy_delta * mz_alpha / mz_delta)); alpha = deg2rad(alpha);
    dv_dt = (P * cos(alpha) - 0.5 * rho * vm^2 * Cx) / mm;
    missile_dstate = [dx_dt, dy_dt, dv_dt, dchi_dt, dm_dt]';
    dstate_dt = [missile_dstate; target_dstate];
end

function dstate_dt = stage2Dynamics(t, state, propeller, geometry, data, K)
    xm = state(1); ym = state(2); vm = state(3); chim = state(4); mm = state(5);
    xt = state(6); yt = state(7); vt = state(8); chit = state(9);

    target_dstate = [vt * cos(chit), vt * sin(chit), 0, 3 / vt]';

    lambda = atan2(yt - ym, xt - xm);
    dlambda_dt = (vt * sin(chit - lambda) - vm * sin(chim - lambda)) / sqrt((yt - ym)^2 + (xt - xm)^2);
    dchi_dt = K * dlambda_dt;

    [P, mdot] = propellerState(t, propeller);
    dx_dt = vm * cos(chim); dy_dt = vm * sin(chim); dm_dt = -mdot;
    
    Mach = vm / MachVel(ym); rho = rho_(ym);
    Cy_alpha = interp1(data.Mach, data.Cy_alpha, Mach, 'linear', 'extrap');
    Cy_delta = interp1(data.Mach, data.Cy_delta, Mach, 'linear', 'extrap');
    mz_alpha = interp1(data.Mach, data.mz_alpha, Mach, 'linear', 'extrap');
    mz_delta = interp1(data.Mach, data.mz_delta, Mach, 'linear', 'extrap');
    Cx = interp1(data.Mach, data.Cx, Mach, 'linear', 'extrap');
    alpha = (2 * mm * 9.81 + mm * vm * dchi_dt) / (rho * vm^2 * geometry.S * (Cy_alpha - Cy_delta * mz_alpha / mz_delta)); alpha = deg2rad(alpha);
    dv_dt = (P * cos(alpha) - 0.5 * rho * vm^2 * Cx) / mm;
    missile_dstate = [dx_dt, dy_dt, dv_dt, dchi_dt, dm_dt]';
    dstate_dt = [missile_dstate; target_dstate];
end

function m = MachVel(alt)
    m = (20.05 * sqrt(Temp(alt)));
end

function t = Temp(alt)
    if alt < 11000
        t = 288.15 - 0.0065 * alt;
    else
        t = 216.65;
    end
end

function [P, mdot] = propellerState(t, propeller)
    if t <= propeller.tb_1
        P = propeller.P_1; mdot = propeller.mdot_1;
    elseif t <= propeller.tb_2 + propeller.tb_1
        P = propeller.P_2; mdot = propeller.mdot_2;
    else
        P = 0; mdot = 0;
    end
end

function [value, isterminal, direction] = hitTarget(~, state)
    x_m = state(1);
    y_m = state(2);
    x_t = state(6);
    y_t = state(7);
    
    distance = sqrt((x_m - x_t)^2 + (y_m - y_t)^2);
    value = distance - 10; % 当距离小于5米时触发事件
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
function [alpha, delta] = postProcess(t, state, propeller, geometry, data, K)
    if t < 2.61
        [alpha, delta] = postProcessStage1(t, state, propeller, geometry, data, K);
    else
        [alpha, delta] = postProcessStage2(t, state, propeller, geometry, data, K);
    end
end

function [alpha, delta] = postProcessStage1(t, state, propeller, geometry, data, K)
    xm = state(1); ym = state(2); vm = state(3); chim = state(4); mm = state(5);
    xt = state(6); yt = state(7); vt = state(8); chit = state(9);

    [P, mdot] = propellerState(t, propeller);
    
    Mach = vm / MachVel(ym); rho = rho_(ym);
    Cy_alpha = interp1(data.Mach, data.Cy_alpha, Mach, 'linear', 'extrap');
    Cy_delta = interp1(data.Mach, data.Cy_delta, Mach, 'linear', 'extrap');
    mz_alpha = interp1(data.Mach, data.mz_alpha, Mach, 'linear', 'extrap');
    mz_delta = interp1(data.Mach, data.mz_delta, Mach, 'linear', 'extrap');
    alpha = 2 * mm * 9.81 / (rho * vm^2 * geometry.S * (Cy_alpha - Cy_delta * mz_alpha / mz_delta)); alpha = deg2rad(alpha);
    delta = -mz_alpha * alpha / mz_delta;
end
function [alpha, delta] = postProcessStage2(t, state, propeller, geometry, data, K)
    xm = state(1); ym = state(2); vm = state(3); chim = state(4); mm = state(5);
    xt = state(6); yt = state(7); vt = state(8); chit = state(9);

    lambda = atan2(yt - ym, xt - xm);
    dlambda_dt = (vt * sin(chit - lambda) - vm * sin(chim - lambda)) / sqrt((yt - ym)^2 + (xt - xm)^2);
    dchi_dt = K * dlambda_dt;

    [P, mdot] = propellerState(t, propeller);
    
    Mach = vm / MachVel(ym); rho = rho_(ym);
    Cy_alpha = interp1(data.Mach, data.Cy_alpha, Mach, 'linear', 'extrap');
    Cy_delta = interp1(data.Mach, data.Cy_delta, Mach, 'linear', 'extrap');
    mz_alpha = interp1(data.Mach, data.mz_alpha, Mach, 'linear', 'extrap');
    mz_delta = interp1(data.Mach, data.mz_delta, Mach, 'linear', 'extrap');
    alpha = (2 * mm * 9.81 + mm * vm * dchi_dt) / (rho * vm^2 * geometry.S * (Cy_alpha - Cy_delta * mz_alpha / mz_delta)); alpha = deg2rad(alpha);
    delta = -mz_alpha * alpha / mz_delta;
end