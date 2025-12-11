function P3_2_Corrected()
    clc; clear;
    B = 0.005;                                  % 弹道系数
    R = 6371004;                                % 地球半径 (m)
    MU = 3.986005e14;                           % 地球引力常数
    initial_cond = [6500; deg2rad(-12); 85000; 0]; 

    options = odeset('Events', @hitGround, 'RelTol', 1e-6, 'AbsTol', 1e-8);
    [t, state] = ode45(@(t, state) dynamics(t, state, B, R, MU), [0 2000], initial_cond, options);

    % --- 绘图与计算 ---
    V = state(:,1);
    gamma = state(:,2);
    h = state(:,3);
    s = state(:,4);
    
    % 计算过载
    g0 = 9.81; % 标准重力加速度用于计算过载倍数
    rho_val = arrayfun(@get_rho, h);
    drag_acc = B .* rho_val .* V.^2;
    overload = drag_acc ./ g0;
    
    fprintf('最大过载: %.2f g\n', max(overload));

    figure('Name', '弹道仿真结果');
    subplot(2,3,1); plot(s/1000, h/1000, 'b'); xlabel('射程 (km)'); ylabel('高度 (km)'); title('轨迹 h-s'); grid on; axis equal;
    subplot(2,3,2); plot(t, V, 'r'); xlabel('时间 (s)'); ylabel('速度 (m/s)'); title('速度 V'); grid on;
    subplot(2,3,3); plot(t, rad2deg(gamma), 'g'); xlabel('时间 (s)'); ylabel('弹道倾角 (deg)'); title('弹道倾角 \gamma'); grid on;
    subplot(2,3,4); plot(t, h/1000, 'b'); xlabel('时间 (s)'); ylabel('高度 (km)'); title('高度 h'); grid on;
    subplot(2,3,5); plot(t, s/1000, 'k'); xlabel('时间 (s)'); ylabel('射程 (km)'); title('射程 s'); grid on;
    subplot(2,3,6); plot(t, overload, 'm'); xlabel('时间 (s)'); ylabel('过载 (g)'); title('阻力过载'); grid on;
end

function rho = get_rho(h_m)
    h_km = h_m / 1000; % 转换为 km
    % lg rho = ... => rho = 10^(...)
    exponent = 0.088136 - 0.0605317 * h_km + 1.37264e-5 * h_km^2;
    rho = 10^exponent; 
end

function dstate = dynamics(~, state, B, R, MU)
    V = state(1); gamma = state(2); h = state(3); s = state(4);
    
    r = R + h;
    rho = get_rho(h);
    g = MU / r^2; % 随高度变化的重力
    
    dvdt = -B * rho * V^2 - g * sin(gamma);
    
    % 避免速度过小导致奇异
    if V > 1
        dgammadt = (V/r - g/V) * cos(gamma);
    else
        dgammadt = 0;
    end
    
    dhdt = V * sin(gamma);
    dsdt = (R/r) * V * cos(gamma);
    
    dstate = [dvdt; dgammadt; dhdt; dsdt];
end

function [value, isterminal, direction] = hitGround(~, state)
    value = state(3);     
    isterminal = 1;       
    direction = -1;       
end