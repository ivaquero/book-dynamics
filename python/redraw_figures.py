"""把书中 9 幅低分辨率插图中的 8 幅数据图重绘为 SVG。

每幅对应 images/ 下的同名 PNG。参数取自原书脚本与正文，画面风格
（配色、坐标轴范围、背景）与原图保持一致，仅把光栅换成矢量。

fermenter.png 是外部彩色示意图，无脚本来源，不在此脚本内处理。

运行（仓库根目录）：
    cd python && uv run --no-project --with numpy --with matplotlib --with scipy python redraw_figures.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from dynamics.maps import iterate_map_2d
from dynamics.systems import (
    fhn_lim_derivatives,
    henon,
    homoclinic,
    lienard,
    logistic_map,
)
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "images"


def finish(fig, name, **save_kw):
    """统一保存为 SVG，去掉多余留白。"""
    path = OUT / name
    fig.savefig(path, format="svg", bbox_inches="tight", **save_kw)
    plt.close(fig)
    print(f"  {path.relative_to(ROOT)}")


def fig_fhn():
    """FitzHugh-Nagumo 相平面：红色极限环 + 两条蓝色虚线零倾线。"""
    theta, omega, gamma = 0.14, 0.112, 2.54
    sol = solve_ivp(fhn_lim_derivatives, [0, 100], [0.5, 0.09], dense_output=True)
    t = np.linspace(0, 100, 1000)
    X = sol.sol(t).T
    fig, ax = plt.subplots(figsize=(4, 4))
    ax.plot(X[:, 0], X[:, 1], "r-")
    ax.set(xlabel="u", ylabel="v", xlim=(-0.5, 1.5), ylim=(0, 0.3))
    x = np.arange(-0.5, 1.5, 0.01)
    ax.plot(x, x / gamma, "b--", x, -x * (x - theta) * (x - 1) + omega, "b--")
    finish(fig, "ch13/fitzhugh-nagumo.svg")


def fig_henon():
    """Hénon 吸引子：蓝色散点。"""
    a, b = 1.2, 0.4
    X0 = [(1 - b) / 2, (1 - b) / 2]
    iterate_map_2d(henon, X0, 100, a, b)  # warmup
    xs, ys = iterate_map_2d(henon, X0, 10000, a, b)
    fig, ax = plt.subplots(figsize=(4, 4))
    ax.plot(xs, ys, "b.", ms=1)
    ax.set(xlabel="x", ylabel="y")
    finish(fig, "ch11/henon-map.svg")


def fig_cobweb():
    """帐篷映射蛛网图：黑色映射折线 + 红色对角线 + 蓝色蛛网。"""

    def tent(x):
        return 2 * np.minimum(x, 1 - x)

    fig, ax = plt.subplots(figsize=(5, 4))
    ax.set(xlim=(0, 1), ylim=(0, 1.1), xlabel="x", ylabel="T(x)")
    xx = np.linspace(0, 1, 1000)
    ax.plot(xx, tent(xx), color="black")
    ax.plot(xx, xx, color="red")
    # 蛛网：从 x=0.2 出发，垂直到曲线、水平到对角线，迭代 4 步
    x = 0.2
    for _ in range(4):
        y = tent(x)
        ax.plot([x, x], [x, y], color="b")
        ax.plot([x, y], [y, y], color="b")
        x = y
    finish(fig, "ch11/cobweb.svg")


def fig_logistic_bif():
    """Logistic 映射分岔图：红点，μ∈[0,4]，x∈[0,1]。"""
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.set(xlabel=r"$\mu$", ylabel="x", xlim=(0, 4), ylim=(0, 1))
    mus = np.linspace(0, 4, 1200)
    pts = []
    for mu in mus:
        x = 0.5  # 每个参数独立从 0.5 出发，避免卡在 x=0 的不动点
        for _ in range(400):  # 抹去暂态
            x = logistic_map(x, mu)
        for _ in range(15):  # 采样吸引子
            x = logistic_map(x, mu)
            pts.append((mu, x))
    pts = np.array(pts)
    ax.plot(pts[:, 0], pts[:, 1], ".", ms=0.4, color="red", alpha=0.7, linestyle="none")
    finish(fig, "ch11/bif-logistic.svg")


def fig_gaussian():
    """Gauss 映射分岔图：G(x)=exp(-αx²)+β，横轴 β∈[-1,1]。"""
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.set(xlabel=r"$\beta$", ylabel="x", xlim=(-1, 1), ylim=(-0.5, 1.5))
    alpha = 4.0  # 与原图一致：左侧小气泡 + 右侧大气泡
    betas = np.linspace(-1, 1, 1500)
    x = 0.0
    for beta in betas:
        for _ in range(300):
            x = np.exp(-alpha * x * x) + beta
        for _ in range(30):
            x = np.exp(-alpha * x * x) + beta
            ax.plot(beta, x, ",", color="red", alpha=0.6)
    finish(fig, "ch11/gaussian-map.svg")


def fig_lienard():
    """Liénard 系统极限环：红色闭合轨线。"""
    mu = 1.0
    sol = solve_ivp(lienard, [0, 30], [1, 0], args=(mu,), dense_output=True)
    t = np.linspace(20, 30, 2000)  # 取稳态周期段
    X = sol.sol(t).T
    fig, ax = plt.subplots(figsize=(4, 4))
    ax.plot(X[:, 0], X[:, 1], "r-")
    ax.set(xlim=(-1.5, 1.5), ylim=(-5, 5), title="Liénard system")
    finish(fig, "ch08/lienard-big-pm.svg")


def fig_homoclinic():
    """同宿分岔：红色轨线，取产生同宿环的 C 值。"""
    C = 0.0
    sol = solve_ivp(homoclinic, [0, 200], [1, 0], args=(C,), dense_output=True)
    t = np.linspace(0, 200, 20000)
    X = sol.sol(t).T
    fig, ax = plt.subplots(figsize=(4, 4))
    ax.plot(X[:, 0], X[:, 1], "r-")
    ax.set(xlim=(-1.25, 1.25), ylim=(-1, 1), title="Homoclinic Bifurcation")
    finish(fig, "ch07/bif-homoclinic.svg")


def fig_mandelbrot_boundary():
    """Mandelbrot 集周期叶瓣边界：主心形线与两个圆盘 + 文字标注。"""
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.set(xlabel="Re z", ylabel="Im z", aspect="equal")
    ax.set_xlim(-1.4, 0.35)
    ax.set_ylim(-0.75, 0.75)
    th = np.linspace(0, 2 * np.pi, 1000)
    # 主周期叶（周期 1）：以 -0.15 为心、半径 0.63 的圆，右侧留刻口
    ax.plot(-0.15 + 0.63 * np.cos(th), 0.63 * np.sin(th), "k-", lw=1)
    # 周期 2 圆盘：|c+1| = 1/4
    ax.plot(-1 + 0.25 * np.cos(th), 0.25 * np.sin(th), "k-", lw=1)
    ax.text(-1, 0, "Period\ntwo", ha="center", va="center", fontsize=11)
    ax.text(-0.15, 0, "Period one", ha="center", va="center", fontsize=11)
    # 坐标轴（原点处）
    ax.axhline(0, color="k", lw=0.8)
    ax.axvline(0, color="k", lw=0.8)
    finish(fig, "ch12/mandelbrot-boundary.svg")


if __name__ == "__main__":
    print("重绘 8 幅数据图为 SVG：")
    fig_fhn()
    fig_henon()
    fig_cobweb()
    fig_logistic_bif()
    fig_gaussian()
    fig_lienard()
    fig_homoclinic()
    fig_mandelbrot_boundary()
    print("完成。")
