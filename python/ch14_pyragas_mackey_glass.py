"""第 14 章：时滞反馈抑制 Mackey–Glass 血细胞振荡（非侵入式反馈的局限）。

方程取第 12 章的写法

    X'(t) = L - Vmax * X(t - tau)^n / (1 + X(t - tau)^n) * X(t)
            + K * (X(t - tau_fb) - X(t))

L = 6、Vmax = 16、n = 9、tau = 2 时系统处于强弛豫振荡（病理性的周期性波动），
平衡点 X* ≈ 0.9702 不稳定。反馈项在 X* 上恒为零，因此不改变目标状态，只改变
它的稳定性——这是 Pyragas 思想；但这里的目标是定态而非周期轨道，故 tau_fb 不
必取轨道周期。

输出：images/pyragas-mackey-glass.svg，并打印正文表 14.1 的数字。

运行（仓库根目录）：
    python -m python.ch14_pyragas_mackey_glass
"""

import matplotlib.pyplot as plt
import numpy as np

from .dynamics.plot_style import save, use_book_style

L = 6.0
VMAX = 16.0
N = 9
TAU = 2.0
TAU_FB = 2.14
GAINS = (1.0, 2.0, 4.0, 8.0, 16.0)
T_END = 300.0
DT = 5e-4
TAIL = 0.9
CHAPTER = 14
NAME = "pyragas-mackey-glass"


def equilibrium():
    """正平衡点：Vmax X^(n+1) - L X^n - L = 0 的唯一正实根。"""
    coeffs = [VMAX] + [0.0] * (N - 1) + [-L, -L]
    roots = np.roots(coeffs)
    return float(next(z.real for z in roots if abs(z.imag) < 1e-12 and z.real > 0))


def integrate(gain, tau_fb, t_end=T_END, dt=DT, x0=1.0):
    """定步长前向 Euler 积分延迟方程，返回完整时间序列。"""
    lag = round(TAU / dt)
    feedback_lag = round(tau_fb / dt) if tau_fb else 0
    steps = int(t_end / dt)

    history = x0 + 0.2 * np.sin(np.linspace(0.0, 8.0 * np.pi, lag + 1))
    buffer = np.zeros(steps + lag + 2)
    buffer[: lag + 1] = history

    x = x0
    series = np.empty(steps + 1)
    series[0] = x
    for i in range(1, steps + 1):
        delayed = buffer[i - 1 - lag]
        hill = delayed**N / (1.0 + delayed**N)
        dx = L - VMAX * hill * x
        if tau_fb:
            dx += gain * (buffer[i - 1 - feedback_lag] - x)
        x = x + dt * dx
        buffer[lag + i] = x
        series[i] = x
    return np.arange(steps + 1) * dt, series


def tail_amplitude(series, frac=TAIL):
    """末段极大值与极小值之差，作为残余振荡幅度的度量。"""
    tail = series[int(len(series) * frac) :]
    return float(tail.max() - tail.min())


def gain_table():
    """打印正文表 14.1 的数据：不同增益下的残余振幅。"""
    free = tail_amplitude(integrate(0.0, 0.0)[1])
    print(f"未受控（K = 0）残余振幅 = {free:.3f}")
    for gain in GAINS:
        amp = tail_amplitude(integrate(gain, TAU_FB)[1])
        print(f"K = {gain:5.2f}：残余振幅 = {amp:.3f}（降为 {amp / free:.1%}）")


def main():
    """画出 K = 0 与 K = 8 的对照时间序列并导出矢量图。"""
    use_book_style()
    xstar = equilibrium()
    fig, (ax_free, ax_ctrl) = plt.subplots(2, 1, figsize=(6.2, 4.4), sharex=True)

    for ax, gain, label in ((ax_free, 0.0, "K = 0"), (ax_ctrl, 8.0, "K = 8")):
        t, x = integrate(gain, TAU_FB if gain else 0.0)
        ax.plot(t, x, lw=0.9)
        ax.axhline(xstar, color="grey", ls="--", lw=0.8)
        ax.set_xlim(100, T_END)
        ax.set_ylim(0, 26)
        ax.set_ylabel("X(t)")
        ax.text(0.02, 0.92, label, transform=ax.transAxes, fontsize=9)

    ax_free.set_title(rf"Pyragas 反馈于 Mackey–Glass（$X^* ≈ {xstar:.3f}$）")
    ax_ctrl.set_xlabel("t")
    save(fig, NAME, CHAPTER)
    return fig


if __name__ == "__main__":
    main()
    gain_table()
