import numpy as np
from matplotlib import pyplot as plt

R_E = 6371e3                # 地球半径，单位：m
MU_E = 3.986004418e14       # 地球引力常数，单位：m^3/s^2

class Solver:
    def __init__(self, h_0, Lff_min, Lff_max, dots):
        self.r_0 = R_E + h_0
        self.Lffs = np.linspace(Lff_min, Lff_max, dots)
        self.states = []
        self.valid_Lffs = []

        for Lff in self.Lffs:
            res = self._calculate(Lff)
            if res is not None:
                self.states.append(res)
                self.valid_Lffs.append(Lff)

        
    def _calculate(self, Lff):
        Psi = Lff / R_E
        q = np.clip(2 * np.tan(Psi / 2) * (1 - np.sin(Psi / 2)) / np.cos(Psi / 2), -1e4, 1e4)
        eps_opt = 0.25 * (np.pi - Psi)
        V_0 = np.sqrt(MU_E * q / self.r_0)
        a = self.r_0 / (2 - q)
        e = np.sqrt(1 - q * (2 - q) * np.cos(eps_opt) ** 2)
        E_reentry = 2 * np.atan(np.tan(Psi / 4) / np.sqrt((1 + e) / (1 - e)))
        M_reentry = E_reentry - e * np.sin(E_reentry)
        Tff = 2 * M_reentry / np.sqrt(MU_E / a ** 3)

        return [q, V_0, eps_opt, Tff]
    
    def plot_results(self):
        if not self.states:
            print("没有有效的计算结果。")
            return

        # 数据转换
        data = np.array(self.states)
        q = data[:, 0]
        V_0 = data[:, 1]
        eps_opt = np.rad2deg(data[:, 2]) # 弧度转角度
        Tff = data[:, 3]
        Lff_km = np.array(self.valid_Lffs) / 1000.0 # m 转 km

        # 绘图
        fig, axs = plt.subplots(2, 2, figsize=(12, 10))
        fig.suptitle(f'Optimal Ballistic Missile Parameters vs Range ($h_0=90$ km)', fontsize=16)

        # 图1: q vs Range
        axs[0, 0].plot(Lff_km, q, 'b-')
        axs[0, 0].set_title('Velocity Coefficient $q_0$')
        axs[0, 0].set_ylabel('$q_0$ (dimensionless)')
        axs[0, 0].grid(True)

        # 图2: V0 vs Range
        axs[0, 1].plot(Lff_km, V_0, 'g-')
        axs[0, 1].set_title('Burn-out Velocity $V_0$')
        axs[0, 1].set_ylabel('$V_0$ (m/s)')
        axs[0, 1].grid(True)

        # 图3: epsilon vs Range
        axs[1, 0].plot(Lff_km, eps_opt, 'r-')
        axs[1, 0].set_title('Optimal Firing Angle $\epsilon_{0}$')
        axs[1, 0].set_ylabel('Angle (deg)')
        axs[1, 0].set_xlabel('Range (km)')
        axs[1, 0].grid(True)

        # 图4: Tff vs Range
        axs[1, 1].plot(Lff_km, Tff, 'k-')
        axs[1, 1].set_title('Free-flight Time $T_{ff}$')
        axs[1, 1].set_ylabel('Time (s)')
        axs[1, 1].set_xlabel('Range (km)')
        axs[1, 1].grid(True)

        plt.tight_layout()
        plt.show()
    
if __name__ == '__main__':
    # 设置范围：避开 0 和 20000 的奇点
    sol = Solver(h_0=90e3, Lff_min=0, Lff_max=2e7, dots=200)
    sol.plot_results()