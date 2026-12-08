"""`python/dynamics` 包的最小回归测试。

运行（仓库根目录）：
    pytest
"""

import itertools

import numpy as np

from python.dynamics.bifurcations import allee, stability
from python.dynamics.integrators import euler_delay, euler_fixed
from python.dynamics.maps import cobweb_points
from python.dynamics.plot_style import figure_path
from python.dynamics.systems import logistic_map, lotka_volterra, rossler


def test_euler_fixed_first_order():
    """dot(x) = -2x 的前向 Euler 全局误差应按 O(h) 收缩。"""
    exact = np.exp(-2.0)
    errs = []
    for h in (0.1, 0.05, 0.025):
        traj, _ = euler_fixed(lambda t, z: -2 * z, [1.0], h, round(1 / h) + 1)
        errs.append(abs(traj[-1, 0] - exact))
    ratios = [a / b for a, b in itertools.pairwise(errs)]
    assert all(1.6 < r < 2.4 for r in ratios), ratios


def test_logistic_map_fixed_points():
    """r = 2 时非零不动点为 1 - 1/r = 0.5。"""
    x = 0.3
    for _ in range(400):
        x = logistic_map(x, 2.0)
    assert abs(x - 0.5) < 1e-6


def test_stability_boolean():
    """Alleey 效应在稳定平衡点处判稳为真，在不稳定点处为假。"""
    a = 100.0
    assert stability(1000.0, allee, a) is True
    assert stability(a, allee, a) is False


def test_cobweb_points_length():
    points = cobweb_points(0.01, 4.0, 50)
    assert len(points) == 50


def test_lotka_volterra_energy_conserved():
    """LV 的首次积分$H = d x - c ln x + b y - a ln y$沿轨线近似不变。"""
    a, b, c, d = 0.5, 0.01, 0.2, 0.005

    def energy(x, y):
        return d * x - c * np.log(x) + b * y - a * np.log(y)

    traj, _ = euler_fixed(lotka_volterra, [2.0, 4.0], 1e-5, 100000)
    h0 = energy(*traj[0])
    h1 = energy(*traj[-1])
    assert abs(h1 - h0) / abs(h0) < 1e-5


def test_rossler_stays_bounded():
    traj, _ = euler_fixed(rossler, [0.0, 1.0, 1.05], 1e-3, 50000)
    assert np.abs(traj[-1000:]).max() < 40.0


def test_euler_delay_constant_history():
    """常历史下 dot(x) = -x(t - tau) 在 tau = 0 时退化为 dot(x) = -x。"""
    traj = euler_delay(lambda x, x_tau: -x_tau, 1.0, 1e-3, 100, tau=0.0)
    assert abs(traj[-1] - np.exp(-0.1)) < 1e-2


def test_figure_path_flat(tmp_path, monkeypatch):
    monkeypatch.setattr("python.dynamics.plot_style.IMAGE_DIR", tmp_path)
    for chapter in (7, "7", "ch7", "07"):
        path = figure_path("probe", chapter)
        assert path.parent == tmp_path, chapter
        assert path.name == "probe.svg"
