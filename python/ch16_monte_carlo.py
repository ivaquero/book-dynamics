"""第 16 章 Monte Carlo 积分算例：估计 $\\int_0^1 x^2 dx$ 并考察收敛阶。

用均匀样本的均值构造估计量，与梯形法在同一目标积分上对比；再扫描样本量
$N$，验证误差按 $O(1/\\sqrt{N})$ 收敛——收敛斜率与维数无关，是该方法的全部优势所在。
"""

import matplotlib.pyplot as plt
import numpy as np

from .dynamics.plot_style import save, use_book_style

SEED = 2024
N = 10_000
H = 0.1
TRUE = 1 / 3
CHAPTER = 16
NAME = "mc-convergence"


def trapezoid(f, a, b, h):
    """复合梯形公式，返回积分值与所用区间数。"""
    x = np.arange(a, b + h / 2, h)
    y = f(x)
    return h * (y[0] / 2 + y[1:-1].sum() + y[-1] / 2), len(x) - 1


def monte_carlo(f, a, b, n, rng):
    """均匀抽样下的积分估计量 $(b-a)\\bar{f}$。"""
    x = rng.uniform(a, b, n)
    return (b - a) * f(x).mean()


def convergence(f, a, b, ns, rng):
    """逐样本量给出 Monte Carlo 误差。"""
    return np.array([abs(monte_carlo(f, a, b, n, rng) - TRUE) for n in ns])


def main():
    use_book_style()
    rng = np.random.default_rng(SEED)
    f = np.square

    mc_value = monte_carlo(f, 0.0, 1.0, N, rng)
    trap_value, n_intervals = trapezoid(f, 0.0, 1.0, H)

    print(f"精确值              = {TRUE:.6f}")
    print(f"Monte Carlo (N={N}) = {mc_value:.6f}，误差 {abs(mc_value - TRUE):.2e}")
    print(
        f"梯形法 (h={H}, {n_intervals} 段) = {trap_value:.6f}，误差 {abs(trap_value - TRUE):.2e}"
    )
    print(f"理论误差量级 σ/√N  = {np.sqrt(4 / 45) / np.sqrt(N):.2e}")

    ns = np.logspace(1, 5, 25).astype(int)
    errs = convergence(f, 0.0, 1.0, ns, np.random.default_rng(SEED))

    fig, (ax_mc, ax_cmp) = plt.subplots(1, 2, figsize=(7.2, 3.0))

    ax_mc.loglog(ns, errs, "o", ms=3, color="tab:blue", label="Monte Carlo")
    ref = errs[0] * (ns / ns[0]) ** -0.5
    ax_mc.loglog(ns, ref, "k--", lw=0.9, label="$O(N^{-1/2})$")
    ax_mc.loglog(
        ns,
        np.full_like(ns, abs(trap_value - TRUE), dtype=float),
        color="tab:orange",
        lw=1.0,
        label=f"梯形法 $h={H}$（固定）",
    )
    ax_mc.set(xlabel="$N$", ylabel="绝对误差", xlim=(10, 1e5), ylim=(1e-5, 1))
    ax_mc.legend(loc="upper right")

    samples = rng.uniform(0.0, 1.0, 600)
    ax_cmp.hist(f(samples), bins=30, density=True, color="tab:blue", alpha=0.6)
    ax_cmp.axvline(TRUE, color="k", lw=1.2, label="$1/3$")
    ax_cmp.axvline(mc_value, color="tab:red", ls="--", lw=1.2, label="估计值")
    ax_cmp.set(xlabel="$x^2$", ylabel="密度", xlim=(0, 1))
    ax_cmp.legend(loc="upper right")

    fig.tight_layout()
    out = save(fig, NAME, CHAPTER)
    print(f"图已保存：{out}")


if __name__ == "__main__":
    main()
