from scipy.optimize import newton
import numpy as np
from constants import *
from matplotlib import pyplot as plt
from matplotlib import patches

class Solver:
    def __init__(self, h_0, v_0, gamma_0, h_e, dt):
        self.h_0 = h_0
        self.v_0 = v_0
        self.gamma_0 = gamma_0
        self.h_e = h_e
        self.r_0 = (h_0 + R_E)
        self.dt = dt

        self.q = (v_0 ** 2) * self.r_0 / MU_E               # 速度系数
        self.E_tot = v_0 ** 2 / 2 - MU_E / self.r_0         # 总能量
        self.H = v_0 * self.r_0 * np.cos(gamma_0)           # 角动量
        self.a = -MU_E / (2 * self.E_tot)                   # 半长轴
        self.p = self.H ** 2 / MU_E                         # 这个应该是焦半径
        self.e = np.sqrt(1 - self.p / self.a)               # 偏心率
        self.T = 2 * np.pi * np.sqrt(self.a ** 3 / MU_E)    # 轨道周期
        self.omega = np.sqrt(MU_E / self.a ** 3)            # 平均角速度

        self.theta_0 = np.acos((self.p / self.r_0 - 1) / self.e)
        self.E_0 = 2 * np.atan(np.sqrt(((1 - self.e) / (1 + self.e))) * np.tan(self.theta_0 / 2))
        self.M_0 = self.E_0 - self.e * np.sin(self.E_0)

        self.M_now = self.M_0                               # 当前时刻的平近点角为初始值
        self.E_now = self.E_0                               # 记录偏近点角，为牛顿法提供初始值
        self.theta_now = self.theta_0

        self.time = 0
    def _propagate(self):
        self.time += self.dt

        self.M_now += self.omega * self.dt                  # 真近点角推进
        self.E_now = newton(
            func = lambda E: E - self.e * np.sin(E) - self.M_now,
            x0 = self.E_now
        )
        prev_theta = self.theta_now
        raw_theta = 2 * np.arctan(np.sqrt((1 + self.e) / (1 - self.e)) * np.tan(self.E_now / 2))
        d_theta = raw_theta - prev_theta
        while d_theta <= -np.pi:
            d_theta += 2 * np.pi
        while d_theta > np.pi:
            d_theta -= 2 * np.pi
            
        self.theta_now = prev_theta + d_theta
        theta = self.theta_now

        r = self.p / (1 + self.e * np.cos(theta))
        h = r - R_E
        V = np.sqrt(MU_E * (2 / r - 1 / self.a))

        gamma = np.arctan(self.e * np.sin(self.theta_now) / (1 + self.e * np.cos(self.theta_now)))
        self.psi = self.theta_now - self.theta_0

        return h, V, gamma, self.psi, self.time
    
    def calculate_full_trajectory(self):
        """计算完整弹道直到再入，返回历史数据列表"""
        t_hist = [self.time]
        h_hist = [self.h_0]
        v_hist = [self.v_0]
        gamma_hist = [self.gamma_0]
        psi_hist = [0.0]
        
        curr_h = self.h_0
        
        while curr_h > self.h_e:
            h, V, gamma, psi, t = self._propagate()
            
            t_hist.append(t)
            h_hist.append(h)
            v_hist.append(V)
            gamma_hist.append(gamma)
            psi_hist.append(psi)
            
            curr_h = h
            
            if t > 20000: # 防止死循环
                break
        final_range = psi_hist[-1] * R_E
        return t_hist, h_hist, v_hist, gamma_hist, psi_hist, final_range
    
    # --- 第一问绘图 ---
    def draw_problem1(self):
        t_hist, h_hist, v_hist, gamma_hist, psi_hist, _ = self.calculate_full_trajectory()
        
        # 单位转换
        h_km = np.array(h_hist) / 1000.0
        v_hist = np.array(v_hist)
        gamma_deg = np.rad2deg(np.array(gamma_hist))
        psi_deg = np.rad2deg(np.array(psi_hist)) # 射程角转度
        t_hist = np.array(t_hist)

        plt.style.use('seaborn-v0_8-whitegrid') 
        fig, axs = plt.subplots(2, 2, figsize=(12, 10))
        fig.suptitle(f'Problem 1: Re-entry Parameters\n($h_0$={self.h_0/1e3}km, $v_0$={self.v_0}m/s)', fontsize=14)

        # 1. 高度 vs 时间
        axs[0, 0].plot(t_hist, h_km, 'b-')
        axs[0, 0].axhline(y=self.h_e/1000, color='r', linestyle='--', label='Atmosphere')
        axs[0, 0].set_title('Altitude vs Time')
        axs[0, 0].set_ylabel('Altitude (km)')
        axs[0, 0].legend()

        # 2. 速度 vs 时间
        axs[0, 1].plot(t_hist, v_hist, 'g-')
        axs[0, 1].set_title('Velocity vs Time')
        axs[0, 1].set_ylabel('Velocity (m/s)')

        # 3. 弹道倾角 vs 时间
        axs[1, 0].plot(t_hist, gamma_deg, 'm-')
        axs[1, 0].set_title('Flight Path Angle ($\gamma$) vs Time')
        axs[1, 0].set_ylabel('Gamma (deg)')

        # 4. [修正] 射程角 Psi vs 时间 (题目要求)
        axs[1, 1].plot(t_hist, psi_deg, 'k-')
        axs[1, 1].set_title('Range Angle ($\Psi$) vs Time') # 这里改对了
        axs[1, 1].set_xlabel('Time (s)')
        axs[1, 1].set_ylabel('Range Angle (deg)')
        
        plt.tight_layout()
        plt.show()

    # --- 第二问绘图：真实几何轨迹 ---
    def draw_problem2(self):
        if self.time == 0:
             _, h_hist, _, _, psi_hist, _ = self.calculate_full_trajectory()
        else:
             # 如果已经跑过，就不存数据了，这只是个 Demo。实际使用请重新 new 一个 Solver
             print("Warning: Solver already ran. Please re-instantiate for clean data.")
             return 

        # 坐标转换：极坐标 (r, psi) -> 笛卡尔坐标 (x, y)
        # 我们把地心放在 (0,0)，发射点放在 Y 轴正方向 (0, R_E+h0)
        # 此时 x = r * sin(psi), y = r * cos(psi)
        r_hist = np.array(h_hist) + R_E
        psi_hist = np.array(psi_hist)
        
        x_traj = r_hist * np.sin(psi_hist)
        y_traj = r_hist * np.cos(psi_hist)

        fig, ax = plt.subplots(figsize=(10, 10))
        
        # 1. 画地球 (蓝色填充)
        earth = patches.Circle((0, 0), R_E, color='lightblue', label='Earth')
        ax.add_patch(earth)
        
        # 2. 画大气层边界 (虚线)
        atm_radius = R_E + self.h_e
        atm = patches.Circle((0, 0), atm_radius, color='gray', fill=False, linestyle='--', label='Atmosphere Limit')
        ax.add_patch(atm)

        # 3. 画弹道
        ax.plot(x_traj, y_traj, 'r-', linewidth=2, label='Trajectory')
        
        # 标记起点和终点
        ax.plot(x_traj[0], y_traj[0], 'go', label='Burn-out')
        ax.plot(x_traj[-1], y_traj[-1], 'rx', label='Re-entry')

        # 设置绘图范围 (局部放大视图)
        # 以弹道为中心稍微外扩一点
        x_min, x_max = min(x_traj), max(x_traj)
        y_min, y_max = min(y_traj), max(y_traj) # y的最小值通常是再入点
        
        margin = 100e3 # 100km margin
        ax.set_xlim(x_min - margin, x_max + margin)
        # Y轴下限只要能看到地球表面即可，不需要看到地心
        ax.set_ylim(y_min - margin, y_max + margin)
        
        ax.set_aspect('equal')
        ax.set_title(f'Problem 2: Free-flight Trajectory (Earth-Fixed Frame)\nRange: {x_traj[-1]/1000:.1f} km')
        ax.set_xlabel('Downrange Distance (m)')
        ax.set_ylabel('Vertical Distance from Earth Center (m)')
        ax.legend(loc='upper right')
        ax.grid(True)
        
        plt.show()

    @staticmethod
    def draw_problem3(h0, v0, he, gamma0_min_deg, gamma0_max_deg, dots):
        gamma_degs = np.linspace(gamma0_min_deg, gamma0_max_deg, dots)
        ranges = []
        
        print("Calculating Problem 3 optimization...")
        for deg in gamma_degs:
            rad = np.deg2rad(deg)
            # --- 关键修改：每次循环创建新对象 ---
            # 因为 gamma 改变会影响 a, e, p, theta0 等所有轨道常数
            # 必须重新初始化！
            temp_solver = Solver(h0, v0, rad, he, dt=10) # dt=10 加快计算速度
            _, _, _, _, _, rng = temp_solver.calculate_full_trajectory()
            ranges.append(rng / 1000.0) # 转换为 km
        
        # 找最大值
        max_idx = np.argmax(ranges)
        max_gamma = gamma_degs[max_idx]
        max_val = ranges[max_idx]

        fig, ax = plt.subplots(figsize=(8, 6))
        ax.plot(gamma_degs, ranges, 'b-o', markersize=4)
        ax.plot(max_gamma, max_val, 'rx', markersize=10, label=f'Max: {max_val:.1f}km @ {max_gamma:.1f}°')
        
        ax.set_title(f'Problem 3: Max Range vs $\gamma_0$')
        ax.set_xlabel('Initial Flight Path Angle (deg)')
        ax.set_ylabel('Ground Range (km)')
        ax.legend()
        ax.grid(True)
        plt.show()

        

if __name__ == '__main__':
    h0 = 90e3
    v0 = 3950
    gamma0 = np.deg2rad(39)
    he = 75e3
    
    # 1. 第一问
    s1 = Solver(h0, v0, gamma0, he, 1)
    s1.draw_problem1()

    # 2. 第二问 (新建对象)
    s2 = Solver(h0, v0, gamma0, he, 1)
    s2.draw_problem2()

    # 3. 第三问 (调用静态方法，传入范围)
    # 建议范围在 30 到 60 度之间寻找
    Solver.draw_problem3(h0, v0, he, 30, 60, 50)