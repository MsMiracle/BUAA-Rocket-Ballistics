% <src/P3_1.m>

clc; clear;
[V_0, gamma_0, m_0, x_0, y_0] = deal(30, 53, 500, 0, 0);        % 初始值
[S, I_sp, m_k, t_b] = deal(0.1, 1500, 211, 5);                  % 仿真参数
g = 9.81;                                                       % 重力加速度
initial_conditions = [V_0; deg2rad(gamma_0); m_0; x_0; y_0];
options = odeset('Events', @hitGround);
[t, state] = ode45(@(t,state) rocket_dynamics(t, state, S, I_sp, m_k, t_b, m_0, g), [0 200], initial_conditions, options);


figure;
subplot(2,3,1);
plot(t, state(:,1), 'LineWidth', 1.5);
xlabel('时间 (s)');
ylabel('速度 V (m/s)');
title('V vs 时间');
grid on;

subplot(2,3,2);
plot(t, rad2deg(state(:,2)), 'LineWidth', 1.5);
xlabel('时间 (s)');
ylabel('飞行路径角 \gamma (deg)');
title('\gamma vs 时间');
grid on;

subplot(2,3,3);
plot(t, state(:,4) / 1000, 'LineWidth', 1.5);
xlabel('时间 (s)');
ylabel('水平距离 x (km)');
title('x vs 时间');
grid on;

subplot(2,3,4);
plot(t, state(:,5) / 1000, 'LineWidth', 1.5);
xlabel('时间 (s)');
ylabel('垂直高度 y (km)');
title('y vs 时间');
grid on;

% 5) m vs time (kg)
subplot(2,3,5);
plot(t, state(:,3), 'LineWidth', 1.5);
xlabel('时间 (s)');
ylabel('质量 m (kg)');
title('m vs 时间');
grid on;

subplot(2,3,6);
plot(state(:,4) / 1000, state(:,5) / 1000, 'LineWidth', 1.5);
xlabel('水平距离 x (km)');
ylabel('垂直高度 y (km)');
title('y vs x (轨迹)');
grid on;

if exist('sgtitle','builtin') || exist('sgtitle','file')
    sgtitle('火箭仿真结果');
end

function rho = rho(h)                                           % 大气密度模型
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

function mdot = mass_flow(m_0, m_k, t_b, t)                     % 燃料质量流率
    if t <= t_b
        mdot = (m_0 - m_k) / t_b;
    else
        mdot = 0;
    end
end

function drag = drag_force(V, S, rho, T)                        % 阻力模型
    a = 20.05 * sqrt(T);                                        % 音速
    M = V / a;                                                  % 马赫数
    if M <= 0.8
        C_d = 0.29;
    elseif M <= 1.068
        C_d = M - 0.51;
    else
        C_d = 0.091 + 0.5 / M;
    end
    drag = 0.5 * rho * V^2 * S * C_d;
end 

function dstate_dt = rocket_dynamics(t, state, S, I_sp, m_k, t_b, m_0, g)  % 动力学模型，state为[V, gamma, m, x, y]
    V = state(1);
    gamma = state(2);
    m = state(3);
    x = state(4);
    y = state(5);
    
    mdot = mass_flow(m_0, m_k, t_b, t);
    T = I_sp * mdot;

    dvdt = T / m - drag_force(V, S, rho(y), temp(y)) / m - g * sin(gamma);
    if V > 1e-6
        dgammadt = - (g * cos(gamma)) / V;
    else
        dgammadt = 0; 
    end
    dmdt = -mdot;
    dxdt = V * cos(gamma);
    dydt = V * sin(gamma);
    
    dstate_dt = [dvdt; dgammadt; dmdt; dxdt; dydt];
end

function [value, isterminal, direction] = hitGround(t, state, varargin)     % 事件函数：检测火箭是否着地
    value = state(5);
    isterminal = 1;
    direction = -1;
end