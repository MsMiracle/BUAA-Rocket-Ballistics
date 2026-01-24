% <src/P9_1.m>

m_0 = 17452;                % 一级火箭初始质量
propeller.mdot = 123.63;    % 燃料流速
m_k = 4362;                 % 关机点质量
propeller.t_k = (m_0 - m_k) / propeller.mdot;   % 关机时间
geometry.S = 1.77;                   % 参考面积
propeller.P_e0 = 31600;     % 地面有效推力
propeller.S_e = 0.447;      % 发动机喷口面积
gamma_k = deg2rad(43);      % 关机点弹道倾角
propeller.t_1 = 7;                    % 转弯时刻
geometry.C_D = 0.25;                 % 阻力系数为常数


rocket_cond0 = [0,0,0,m_0,0,0,0]';        % 火箭初始状态量，[x,y,v,m,vlg,vld,vlp]
[t, states] = ode45(@(t, state) dynamics(t, state, propeller, geometry), [0, propeller.t_k], rocket_cond0);

figure;
subplot(3,3,1); 
plot(states(:,1), states(:,2), 'b'); grid on; hold on; title('x vs y');
subplot(3,3,2); 
plot(t(:, 1), states(:, 1), 'b'); grid on; hold on; title('x vs t');
subplot(3,3,3);
plot(t(:, 1), states(:, 2), 'b'); grid on; hold on; title('y vs t');
subplot(3,3,4); 
plot(t(:, 1), states(:, 3), 'b'); grid on; hold on; title('v vs t');
subplot(3,3,5); 
plot(t(:, 1), states(:, 4), 'b'); grid on; hold on; title('m vs t');
subplot(3,3,6);  
plot(t(:, 1), states(:, 5), 'b'); grid on; hold on; title('Velocity loss due to grav vs t');
subplot(3,3,7); 
plot(t(:, 1), states(:, 6), 'b'); grid on; hold on; title('Velocity loss due to drag vs t');
subplot(3,3,8); 
plot(t(:, 1), states(:, 7), 'b'); grid on; hold on; title('Velocity loss due to pres vs t');

function dstate_dt = dynamics(t, state, propeller, geometry)
    x = state(1); y = state(2); v = state(3); m = state(4);
    [rho, p, temp] = get_atmosphere_1976(y); g = gravity(y);
    gamma = gamma_program(t, propeller);
    dmdt = -propeller.mdot;
    dxdt = v * cos(gamma);
    dydt = v * sin(gamma);
    dvdt = (propeller.P_e0 * g + propeller.S_e * (101325 - p) - 0.5 * geometry.C_D * rho * v^2 * geometry.S) / m - g * sin(gamma);
    dvlgdt = g * sin(gamma);
    dvlddt = rho * v^2 * geometry.S * geometry.C_D / (2 * m);
    dvlpdt = propeller.S_e * p / m;
    dstate_dt = [dxdt, dydt, dvdt, dmdt, dvlgdt, dvlddt, dvlpdt]';
end

function gamma = gamma_program(time, propeller)
    gamma_k = deg2rad(43);      % 关机点弹道倾角
    pi = 3.14159265358;
    if time < propeller.t_1
        gamma = pi / 2;
    elseif time <= propeller.t_k
        gamma = (pi / 2 - gamma_k) * (time - propeller.t_k)^2 / (propeller.t_1 - propeller.t_k)^2 + gamma_k;
    end
end

function [rho, p, T] = get_atmosphere_1976(h)
% GET_ATMOSPHERE_1976 计算1976美国标准大气模型参数
% 输入:
%   h   - 几何高度 (m), 可以是标量或向量
% 输出:
%   rho - 大气密度 (kg/m^3)
%   p   - 大气压强 (Pa)
%   T   - 气温 (K)

    %% 1. 定义物理常数
    g0 = 9.80665;       % 重力加速度 (m/s^2)
    R  = 287.053;       % 干空气气体常数 (J/(kg*K))
    
    % 海平面标准条件 (Layer 0)
    P0 = 101325;        % 海平面压强 (Pa)
    T0 = 288.15;        % 海平面温度 (K)
    
    % 对流层参数
    L      = 0.0065;    % 气温直减率 (K/m)
    h_trop = 11000;     % 对流层顶高度 (m)

    %% 2. 初始化输出变量
    T   = zeros(size(h));
    p   = zeros(size(h));
    rho = zeros(size(h));

    %% 3. 第一层：对流层 (Troposphere, h <= 11000m)
    % 温度随高度线性降低，压强按多变过程变化
    idx_trop = h <= h_trop;
    
    if any(idx_trop)
        % 温度公式: T = T0 - L*h
        T(idx_trop) = T0 - L .* h(idx_trop);
        
        % 压强公式
        exponent = g0 / (R * L);
        p(idx_trop) = P0 .* (T(idx_trop) ./ T0) .^ exponent;
    end

    %% 4. 第二层：平流层 (Stratosphere, 11000m < h <= 20000m)
    % 温度保持恒定 (等温层)，压强按指数规律衰减
    idx_strat = h > h_trop;
    
    if any(idx_strat)
        % 首先计算 11km 处的基准值 (交界点)
        T11 = T0 - L * h_trop;
        P11 = P0 * (T11 / T0) ^ (g0 / (R * L));
        
        % 温度公式: 恒定
        T(idx_strat) = T11;
        
        % 压强公式: 指数衰减
        % p = P11 * exp( -g0/(R*T) * (h - h11) )
        delta_h = h(idx_strat) - h_trop;
        p(idx_strat) = P11 .* exp(-g0 .* delta_h ./ (R * T11));
    end

    %% 5. 计算密度 (理想气体状态方程)
    % rho = p / (R*T)
    rho = p ./ (R .* T);

end
function g = gravity(h)
    g0 = 9.81;
    r_e = 6371e3;
    g = g0 * (r_e / (r_e + h))^2;
end