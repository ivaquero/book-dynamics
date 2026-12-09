"""导出 ch01–ch04、ch06–ch14 与符号计算数值基线，供 julia/Dynamics 契约测试比对。

运行（仓库根目录）：
    .venv/Scripts/python.exe tests/export_baselines.py

产出 julia/Dynamics/test/baselines/ch01.jl–ch04.jl、ch06.jl–ch14.jl（Julia 字面量 NamedTuple）。
双轨迁移期间每迁一章，在此追加对应章节的基线条目。
"""

import sys
from pathlib import Path

import numpy as np
from scipy import linalg

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from python.dynamics.bifurcations import (
    allee,
    budworm,
    hopf,
    lac,
    logistic,
    number_track,
    opinion,
    snic,
    stability,
    track_in_3D,
)
from python.dynamics.fractals import complex_set, julia_set
from python.dynamics.integrators import euler_delay, euler_fixed
from python.dynamics.maps import cobweb_points, iterate_map_2d
from python.dynamics.plotting import derivatives, fhn_nullclines
from python.dynamics.systems import (
    HPG,
    HPG2,
    SEIR,
    SIR,
    Holling_Tanner,
    FHN,
    FHN_coupled,
    bz_reaction,
    clarinet,
    fhn_lim_derivatives,
    food_chain,
    henon,
    lorenz,
    logistic_map,
    mckey_glass,
    pulsed_FHN_coupled_factory,
    pulsed_FHN_factory,
    rossler,
    collins,
    duffing,
    duffing_simple,
    hamiltonian_4d,
    hamiltonian_fun,
    homoclinic,
    lienard,
    logistic_eq,
    lotka_volterra,
    poincare_derivatives,
    poincare_dx_dt,
)

OUT = ROOT / "julia" / "Dynamics" / "test" / "baselines"


def jl(x):
    """浮点/嵌套序列 -> Julia 字面量。"""
    if isinstance(x, (float, np.floating)):
        return repr(float(x))
    if isinstance(x, (int, np.integer)):
        return repr(int(x))
    if isinstance(x, (complex, np.complexfloating)):
        return f"complex({jl(x.real)}, {jl(x.imag)})"
    return "[" + ", ".join(jl(v) for v in x) + "]"


def ch01():
    from scipy import integrate

    m = np.array([[9 / 7, -4 / 7], [8 / 7, -9 / 7]])
    eigvals = sorted(linalg.eig(m)[0].real)

    traj, _ = euler_fixed(lambda t, z: clarinet(t, z, 1), [2.0, 1.0], 0.01, 500)
    clarinet_last = traj[-1]

    pts = [[0.0, 0.0], [1.0, 1.0], [2.0, 3.0]]
    collins_rhs = [collins(0.0, p) for p in pts]

    coefs = tuple(np.array([9 / 7, -4 / 7, 8 / 7, -9 / 7]))
    sol = integrate.solve_ivp(
        derivatives,
        (0, 10),
        [2.0, 1.0],
        args=coefs,
        dense_output=True,
        rtol=1e-10,
        atol=1e-12,
    )
    critical_traj_end = sol.sol(10.0)

    ortho_eigvals = sorted(linalg.eig(np.array([[2.0, 1.0], [1.0, 2.0]]))[0].real)

    return {
        "eigvals": eigvals,
        "clarinet_euler_last": clarinet_last,
        "collins_rhs": collins_rhs,
        "critical_traj_end": critical_traj_end,
        "ortho_eigvals": ortho_eigvals,
    }


def ch02():
    """ch02 基线：右端函数逐点取值、固定步长 Euler、高精度参考解终点。"""
    from scipy.integrate import solve_ivp

    rhs = {
        "lv_rhs": lotka_volterra(0.0, [1.0, 2.0]),
        "lv_rhs_coefs": lotka_volterra(0.0, [1.0, 2.0], [1.0, 0.7, 0.35, 1.0]),
        "ht_rhs": Holling_Tanner(0.0, [7.0, 0.1]),
        "logistic_rhs": [logistic_eq(0.0, 50.0)],
        "sir_rhs": SIR(0.0, [9999.0, 1.0, 0.0]),
        "seir_rhs": SEIR(0.0, [999999.0, 0.0, 1.0, 0.0], 0.6),
    }

    # 与 Julia euler_fixed 逐步一致
    traj, _ = euler_fixed(lambda t, z: lotka_volterra(t, z), [80.0, 60.0], 0.01, 500)
    rhs["euler_last"] = traj[-1]

    # 高精度参考解，校验 Julia solve_traj（RK4）终点
    def ref(func, u0, tspan):
        sol = solve_ivp(func, tspan, u0, dense_output=True, rtol=1e-10, atol=1e-12)
        return sol.sol(tspan[1])

    rhs["logistic_end"] = ref(logistic_eq, [50.0], (0.0, 50.0))
    rhs["sir_end"] = ref(SIR, [9999.0, 1.0, 0.0], (0.0, 50.0))
    rhs["seir_end"] = ref(
        lambda t, z: SEIR(t, z, 1.0), [999999.0, 0.0, 1.0, 0.0], (0.0, 100.0)
    )
    return rhs


def ch03():
    """ch03 基线：Duffing 右端、哈密顿量取值、高精度参考解终点。"""
    from scipy.integrate import solve_ivp

    rhs = {
        "duffing_rhs": duffing_simple(0.0, [1.0, 0.0], 0.01),
        "duffing_rhs_eps0": duffing_simple(0.0, [2.0, 1.0], 0.0),
        "hamiltonian_pts": [
            hamiltonian_fun(x, y) for x, y in [(0.0, 0.0), (0.0, 2.0), (np.pi, 0.0)]
        ],
    }

    # 高精度参考解，校验 Julia solve_traj（RK4）在短窗与长窗的终点
    def ref(t_end):
        sol = solve_ivp(
            lambda t, z: duffing_simple(t, z, 0.01),
            (0.0, t_end),
            [1.0, 0.0],
            dense_output=True,
            rtol=1e-12,
            atol=1e-14,
        )
        return sol.sol(t_end)

    rhs["duffing_end20"] = ref(20.0)
    rhs["duffing_end100"] = ref(100.0)
    return rhs


def ch04():
    """ch04 基线：分岔右端、根计数、稳定性标记与轨迹终点。"""
    from scipy.integrate import solve_ivp

    rhs = {
        "logistic_rhs": [logistic(0.5, 0.2, 0.3)],
        "budworm_rhs": [budworm(2.0, 10.0, 0.3)],
        "hopf_rhs": hopf(0.0, [1.0, 0.5], 0.4),
        "snic_rhs": snic(0.0, [0.5, 0.2], -0.5),
        "opinion_rhs": [opinion(0.3, 1.3)],
        "lac_rhs": [lac(2.0, 0.006, 0.2)],
        "allee_rhs": [allee(200.0, 100.0)],
        "number_track": number_track(
            [0.0, 0.25, 0.5, 0.75, 1.0], [0.0, 0.25, 0.5, 0.75, 1.0]
        ),
        "stability_flags": [
            float(stability(0.5, logistic, 0.2, 0.3)),
            float(stability(0.99, opinion, 1.3)),
            float(stability(0.0, allee, 100.0)),
        ],
    }

    stable, unstable = track_in_3D([0.1, 0.3], [10.0, 20.0])
    rhs["track3d_stable"] = stable
    rhs["track3d_unstable"] = unstable

    for name, func, mu in (("hopf_end", hopf, 0.4), ("snic_end", snic, -0.5)):
        sol = solve_ivp(
            lambda t, z: func(t, z, mu),
            (0.0, 20.0),
            [1.0, 0.0],
            dense_output=True,
            rtol=1e-12,
            atol=1e-14,
        )
        rhs[name] = sol.sol(20.0)

    # ch04 新复现脚本：受迫 Duffing、4D 哈密顿、庞加莱系统
    rhs["forced_duffing_rhs"] = duffing(0.0, [1.0, 0.0], 1, -1, 1.25, 0.5, 0.3)
    rhs["forced_duffing_rhs_t1"] = duffing(1.0, [0.5, -0.2], 1, -1, 1.25, 0.5, 0.3)
    rhs["hamiltonian4d_rhs"] = hamiltonian_4d(0.0, [0.5, 1.5, 0.5, 0.0], np.sqrt(2), 1)
    rhs["poincare_derivatives_rhs"] = poincare_derivatives(0.0, [1.0, 0.0])
    rhs["poincare_dx_dt_rhs"] = poincare_dx_dt([0.5, 0.5], 0.0)

    def ref(func, u0, tspan, args=()):
        sol = solve_ivp(
            func, tspan, u0, args=args, dense_output=True, rtol=1e-12, atol=1e-14
        )
        return sol.sol(tspan[1])

    rhs["forced_duffing_end10"] = ref(
        duffing, [1.0, 0.0], (0.0, 10.0), (1, -1, 1.25, 0.5, 0.3)
    )
    rhs["hamiltonian4d_end10"] = ref(
        hamiltonian_4d, [0.5, 1.5, 0.5, 0.0], (0.0, 10.0), (np.sqrt(2), 1)
    )
    rhs["poincare_end10"] = ref(poincare_derivatives, [1.0, 0.0], (0.0, 10.0))
    return rhs


def ch06():
    """ch06 基线：同宿分岔右端与高精度参考解终点。"""
    from scipy.integrate import solve_ivp

    sol = solve_ivp(
        homoclinic,
        (0.0, 5.0),
        [1.0, 0.0],
        args=(0.0,),
        dense_output=True,
        rtol=1e-12,
        atol=1e-14,
    )
    return {
        "homoclinic_rhs": homoclinic(0.0, [1.0, 0.0], 0.0),
        "homoclinic_rhs_c01": homoclinic(0.0, [0.5, 0.2], 0.1),
        "homoclinic_end5": sol.sol(5.0),
    }


def ch07():
    """ch07 基线：Liénard 右端与高精度参考解终点。"""
    from scipy.integrate import solve_ivp

    sol = solve_ivp(
        lienard,
        (0.0, 5.0),
        [1.0, 0.0],
        args=(1.0,),
        dense_output=True,
        rtol=1e-12,
        atol=1e-14,
    )
    return {
        "lienard_rhs": lienard(0.0, [1.0, 0.0], 1.0),
        "lienard_rhs_mu2": lienard(0.0, [0.5, -0.2], 2.0),
        "lienard_end5": sol.sol(5.0),
    }


def ch08():
    """ch08 基线：连续混沌系统右端、Euler 终态与短时高精度参考解。"""
    from scipy.integrate import solve_ivp

    p_bz = (3.1746e-5, 1, 0.0099, 2.4802e-5)
    traj, _ = euler_fixed(rossler, [1.0, 1.0, 1.0], 0.01, 500)

    def ref(func, u0, t_end, args=()):
        sol = solve_ivp(func, (0.0, t_end), u0, args=args, dense_output=True,
                        rtol=1e-12, atol=1e-14)
        return sol.sol(t_end)

    return {
        "lorenz_rhs": lorenz(0.0, [0.0, 1.0, 1.05], 10, 2.667, 28),
        "rossler_rhs": rossler(0.0, [1.0, 1.0, 1.0]),
        "hpg_rhs": HPG(0.0, [1.0, 0.2, 2.0]),
        "hpg2_rhs": HPG2(0.0, [1.5, 0.0]),
        "food_chain_rhs": food_chain(0.0, [1.0, 0.5, 8.0]),
        "bz_rhs": bz_reaction(0.0, [0.0, 0.0, 0.1], *p_bz),
        "rossler_euler_last": traj[-1],
        "lorenz_end1": ref(lorenz, [0.0, 1.0, 1.05], 1.0, (10, 2.667, 28)),
        "rossler_end1": ref(rossler, [1.0, 1.0, 1.0], 1.0),
        "hpg_end5": ref(HPG, [1.0, 0.2, 2.0], 5.0),
        "hpg2_end5": ref(HPG2, [1.5, 0.0], 5.0),
        "food_chain_end5": ref(food_chain, [1.0, 0.5, 8.0], 5.0),
    }


def ch09():
    """ch09 基线：Leslie 矩阵 50 步终态与特征值。"""
    L = np.array([[0, 3, 1], [0.3, 0, 0], [0, 0.5, 0]])
    X0 = np.array([[1000], [2000], [3000]])
    x50 = np.round(np.linalg.matrix_power(L, 50) @ X0).ravel()
    eigvals = sorted(np.linalg.eig(L)[0].real.tolist())
    return {"leslie_x50": x50, "leslie_eigvals": eigvals}


def _henon_lyap_short(iterations, a=1.2, b=0.4):
    """本地实现，避免 python/dynamics/maps.py 对已移除 attractors 模块的依赖。"""
    x, y = 0.0, 0.0
    u1, u2 = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    s1 = s2 = 0.0
    for _ in range(iterations):
        xn, yn = henon([x, y], a, b)
        J = np.array([[-2 * a * x, 1], [b, 0]])
        v1, v2 = J @ u1, J @ u2
        n1 = np.linalg.norm(v1)
        u1 = v1 / n1
        u2 = v2 - np.dot(v2, u1) * u1
        n2 = np.linalg.norm(u2)
        u2 = u2 / n2
        s1 += np.log(n1)
        s2 += np.log(n2)
        x, y = xn, yn
    return [s1 / iterations, s2 / iterations]


def ch10():
    """ch10 基线：映射右端、蛛网迭代与短时 Lyapunov 指数。"""
    X, Y = iterate_map_2d(henon, [0.3, 0.3], 10, 1.2, 0.4)
    return {
        "logistic_map_pts": [logistic_map(0.4, 4), logistic_map(0.99, 4)],
        "cobweb_first10": cobweb_points(0.01, 4, 10),
        "henon_rhs": henon([1.0, 0.5], 1.2, 0.4),
        "henon_first10": [x for pair in zip(X, Y) for x in pair],
        "lyap_short20": _henon_lyap_short(20),
    }


def ch11():
    """ch11 基线：Julia / Mandelbrot 逃逸计数的抽样点。"""
    J = julia_set(complex(0.9, 0.5))
    _, _, Q = complex_set(50, 200, [-2, 2, -2, 2], "Mandelbrot")
    return {
        "julia_samples": [J[0, 0], J[100, 100], J[150, 50]],
        "mandel_samples": [Q[100, 100], Q[100, 50], Q[150, 150], Q[50, 150]],
    }


def ch12():
    """ch12 基线：Lambert W 主支、DDE 时间步法与 Mackey–Glass 延迟 Euler。"""
    from scipy.special import lambertw

    def dde_steps(tau, t_end=30.0, dt=0.002):
        n = round(t_end / dt)
        n_tau = round(tau / dt)
        x = np.ones(n + 1)
        for i in range(1, n + 1):
            x[i] = x[i - 1] - dt * x[max(i - n_tau, 0)]
        return x[-1]

    x = euler_delay(
        lambda X, X_tau: mckey_glass(X, X_tau, 9), 2, 0.01, 1000, 0.2, history_value=0.5
    )
    return {
        "lambertw_roots": [lambertw(-t) for t in (0.05, 0.5, 1.0, 2.0, 4.0)],
        "dde_step_ends": [dde_steps(1.0), dde_steps(2.0)],
        "mckey_rhs": [mckey_glass(1.0, 0.5, 9)],
        "mckey_euler_last": [x[-1]],
    }


def ch13():
    """ch13 基线：FHN 右端、脉冲/耦合 Euler 终点、极限环参考解、零倾斜线。"""
    from scipy.integrate import solve_ivp

    ts = np.arange(0, 4, 0.01)
    traj, _ = euler_fixed(pulsed_FHN_factory(1, 1.2, 0.03), [0, 0], 0.01, len(ts))
    coupled, _ = euler_fixed(
        pulsed_FHN_coupled_factory(1, 1.2, 0.025), [0, 0, 0, 0], 0.01, len(ts)
    )
    sol = solve_ivp(
        fhn_lim_derivatives, (0, 100), [0.5, 0.09], dense_output=True,
        rtol=1e-10, atol=1e-12,
    )
    W, w = fhn_nullclines(
        np.array([-0.5, 0.0, 0.5, 1.0]), theta=0.1, gamma_slope=2.0
    )
    return {
        "fhn_rhs": FHN(0, [0.2, 0.1], I_ext=0.03),
        "fhn_euler_last": traj[-1],
        "fhn_coupled_rhs": FHN_coupled([0.1, 0, 0.2, 0], 0.025),
        "fhn_coupled_euler_last": coupled[-1],
        "fhn_lim_rhs": fhn_lim_derivatives(0, [0.5, 0.09]),
        "fhn_lim_end": sol.sol(100.0),
        "fhn_nullclines": [W.tolist(), w.tolist()],
    }


def ch14():
    """ch14 基线：OGY 捕获、Pyragas-Lorenz 短时终点、Mackey-Glass 反馈终点。"""
    # OGY：与 Julia 脚本使用同一初始条件（python 脚本由 rng(42) 抽取）
    x0, r = 0.6095824194223853, 3.8
    x_fixed = 1 - 1 / r
    lambda_u = r * (1 - 2 * x_fixed)
    b_lin = x_fixed * (1 - x_fixed)
    n_free, n_ctrl, dr_max = 150, 500, 0.05
    n_total = n_free + n_ctrl
    xs = np.empty(n_total)
    drs = np.zeros(n_total)
    xs[0] = x0
    captured = None
    for n in range(1, n_total):
        if n > n_free:
            ideal = -lambda_u * (xs[n - 1] - x_fixed) / b_lin
            if abs(ideal) <= dr_max:
                drs[n] = ideal
                captured = n if captured is None else captured
        xs[n] = (r + drs[n]) * xs[n - 1] * (1 - xs[n - 1])

    # Pyragas-Lorenz（缩短到 T=50 以保持测试轻量，积分格式与章内脚本相同）
    sigma, rho, beta = 10.0, 28.0, 8 / 3
    target = np.array([np.sqrt(beta * (rho - 1))] * 2 + [rho - 1])

    def lorenz(s):
        return np.array([sigma * (s[1] - s[0]), s[0] * (rho - s[2]) - s[1],
                         s[0] * s[1] - beta * s[2]])

    def rk4(s, u, dt):
        k1 = lorenz(s) + u
        k2 = lorenz(s + 0.5 * dt * k1) + u
        k3 = lorenz(s + 0.5 * dt * k2) + u
        k4 = lorenz(s + dt * k3) + u
        return s + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)

    def lorenz_integrate(t_total, dt, tau, gain, t_switch, start):
        n_steps = int(round(t_total / dt))
        n_tau = int(round(tau / dt))
        traj = np.empty((n_steps, 3))
        traj[0] = start
        for i in range(1, n_steps):
            u = np.zeros(3)
            if i * dt >= t_switch:
                u = gain * (traj[max(i - n_tau, 0)] - traj[i - 1])
            traj[i] = rk4(traj[i - 1], u, dt)
        return traj

    # 从 t=0 起接入控制：避开接入前混沌段对舍入误差的放大，便于严格契约比对
    lor = lorenz_integrate(20.0, 0.005, 0.5, 2.0, 0.0, np.array([1.0, 1.0, 1.0]))

    # Mackey-Glass：T=50、dt=5e-4，索引语义与章内脚本一致
    n, L, vmax, tau, tau_fb, dt = 9, 6.0, 16.0, 2.0, 2.14, 5e-4
    coeffs = [vmax] + [0.0] * (n - 1) + [-L, -L]
    roots = np.roots(coeffs)
    x_star = float(next(z.real for z in roots if abs(z.imag) < 1e-12 and z.real > 0))

    def mg_integrate(gain, tau_feedback, t_end=50.0, start=1.0):
        lag = round(tau / dt)
        feedback_lag = round(tau_feedback / dt) if tau_feedback else 0
        steps = int(t_end / dt)
        history = start + 0.2 * np.sin(np.linspace(0.0, 8 * np.pi, lag + 1))
        buffer = np.zeros(steps + lag + 2)
        buffer[: lag + 1] = history
        x = start
        for i in range(1, steps + 1):
            delayed = buffer[i - 1 - lag]
            hill = delayed**n / (1.0 + delayed**n)
            dx = L - vmax * hill * x
            if tau_feedback:
                dx += gain * (buffer[i - 1 - feedback_lag] - x)
            x = x + dt * dx
            buffer[lag + i] = x
        return x

    return {
        "ogy_x_last": [xs[-1]],
        "ogy_dr_sum": [float(np.sum(np.abs(drs)))],
        "ogy_captured": [captured],
        "pyragas_lorenz_end": lor[-1],
        "pyragas_lorenz_target": target,
        "mg_equilibrium": [x_star],
        "mg_feedback_end": [mg_integrate(8.0, tau_fb)],
    }


def ch_sympy():
    """符号计算基线（对应 python/sympy/*.py）。"""
    from sympy import Derivative, Function, Poly, Rational, Symbol, series, symbols

    from python.dynamics.symbolic import (
        compute_fixed_points_and_jacobian,
        compute_reduced,
        groebner_basis,
        s_polynomial_sym,
        solve_analytic,
        solve_power_series,
        tent_map,
    )

    x, y, z = symbols("x y z")

    # Gröbner 基（字典序，含 x 的生成元整数化）
    G = groebner_basis(
        [x + y**2 - x**3, 4 * x**3 - 12 * x * y**2 + x**4 + 2 * x**2 * y**2 + y**4],
        (x, y),
        order="lex",
    )
    g1, g2 = G.exprs[0], G.exprs[1]  # SymPy 已给出本原整系数生成元
    groebner_g1 = [
        float(g1.coeff(x)),
        float(g1.coeff(y**10)),
        float(g1.coeff(y**8)),
        float(g1.coeff(y**6)),
        float(g1.coeff(y**4)),
        float(g1.coeff(y**2)),
    ]
    groebner_g2 = [float(g2.coeff(y**k)) for k in (12, 10, 8, 6, 4)]

    # 多除式约化的余式
    f = x**4 + y**4 + z**4
    ra = compute_reduced(f, [x**2 + y, z**2 * y - 1, y - z**2])[1]
    rb = compute_reduced(f, [y - z**2, z**2 * y - 1, x**2 + y])[1]
    reduced_ra = [float(ra.coeff(z**4)), float(ra.subs({x: 0, y: 0, z: 0}))]
    reduced_rb = [float(rb.coeff(z**8)), float(rb.coeff(z**4))]

    # S-多项式
    s = s_polynomial_sym(x - 13 * y**2 - 12 * z**3, x**2 - x * y + 92 * z)
    spoly = [
        float(s.coeff(x * y**2)),
        float(s.coeff(x * y)),
        float(s.coeff(x * z**3)),
        float(s.coeff(z)),
    ]

    # 帐篷映射（原脚本语义：x 不更新）
    tent, xv = [], Rational(1, 5)
    for _ in range(10):
        yv = tent_map(xv, 2)
        tent += [float(xv), float(yv)]

    # 幂级数与解析解的系数
    t = Symbol("t")
    func = Function("x")
    ode = Derivative(func(t), t) + t * func(t) - t**3
    partial = Poly(solve_power_series(ode, func(t), n=8, ics={func(0): 1}).rhs.removeO(), t)
    exact = solve_analytic(ode, n=8, ics={func(0): 1})
    exact_poly = Poly(series(exact.rhs, t, 0, 8).removeO(), t)
    series_coeffs = [float(partial.coeff_monomial(t**k)) for k in range(8)]
    analytic_coeffs = [float(exact_poly.coeff_monomial(t**k)) for k in range(8)]

    # Holling–Tanner 不动点、雅可比与特征值
    N = symbols("N")
    phi, omega = 0.2, 6 / 7
    dx = x * (1 - x / 7) - omega * x * y / (1 + x)
    dy = phi * y * (1 - N * y / x)
    ht = {}
    for tag, val in (("05", 0.5), ("1", 1.0)):
        rows = compute_fixed_points_and_jacobian([dx.subs(N, val), dy.subs(N, val)], (x, y))
        pts, jac, eig = [], [], []
        for row in rows:
            pts += [float(v) for v in row["point"]]
            jac += [float(v) for v in row["jac"]]
            eig += [complex(v) for v in row["eigenvals"]]
        ht[f"ht{tag}_points"] = pts
        ht[f"ht{tag}_jac"] = jac
        ht[f"ht{tag}_eig"] = eig

    return {
        "groebner_g1": groebner_g1,
        "groebner_g2": groebner_g2,
        "reduced_ra": reduced_ra,
        "reduced_rb": reduced_rb,
        "spoly": spoly,
        "tent_seq": tent,
        "series_coeffs": series_coeffs,
        "analytic_coeffs": analytic_coeffs,
        **ht,
    }


def main():
    sections = {
        "ch01": ch01(),
        "ch02": ch02(),
        "ch03": ch03(),
        "ch04": ch04(),
        "ch06": ch06(),
        "ch07": ch07(),
        "ch08": ch08(),
        "ch09": ch09(),
        "ch10": ch10(),
        "ch11": ch11(),
        "ch12": ch12(),
        "ch13": ch13(),
        "ch14": ch14(),
        "ch_sympy": ch_sympy(),
    }
    for name, data in sections.items():
        lines = [
            "# 自动生成，勿手改：python tests/export_baselines.py",
            f"const {name.upper()} = (",
        ]
        lines += [f"    {k} = {jl(v)}," for k, v in data.items()]
        lines.append(")")
        path = OUT / f"{name}.jl"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        print(f"  {path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
