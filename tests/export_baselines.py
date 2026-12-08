"""导出 ch01–ch04、ch06、ch07 数值基线，供 julia/Dynamics 契约测试比对。

运行（仓库根目录）：
    .venv/Scripts/python.exe tests/export_baselines.py

产出 julia/Dynamics/test/baselines/ch01.jl–ch04.jl、ch06.jl、ch07.jl（Julia 字面量 NamedTuple）。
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
from python.dynamics.integrators import euler_fixed
from python.dynamics.plotting import derivatives
from python.dynamics.systems import (
    SEIR,
    SIR,
    Holling_Tanner,
    clarinet,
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
            (0.0, t_end), [1.0, 0.0], dense_output=True, rtol=1e-12, atol=1e-14,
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
            lambda t, z: func(t, z, mu), (0.0, 20.0), [1.0, 0.0],
            dense_output=True, rtol=1e-12, atol=1e-14,
        )
        rhs[name] = sol.sol(20.0)

    # ch04 新复现脚本：受迫 Duffing、4D 哈密顿、庞加莱系统
    rhs["forced_duffing_rhs"] = duffing(0.0, [1.0, 0.0], 1, -1, 1.25, 0.5, 0.3)
    rhs["forced_duffing_rhs_t1"] = duffing(1.0, [0.5, -0.2], 1, -1, 1.25, 0.5, 0.3)
    rhs["hamiltonian4d_rhs"] = hamiltonian_4d(
        0.0, [0.5, 1.5, 0.5, 0.0], np.sqrt(2), 1
    )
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
        homoclinic, (0.0, 5.0), [1.0, 0.0], args=(0.0,),
        dense_output=True, rtol=1e-12, atol=1e-14,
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
        lienard, (0.0, 5.0), [1.0, 0.0], args=(1.0,),
        dense_output=True, rtol=1e-12, atol=1e-14,
    )
    return {
        "lienard_rhs": lienard(0.0, [1.0, 0.0], 1.0),
        "lienard_rhs_mu2": lienard(0.0, [0.5, -0.2], 2.0),
        "lienard_end5": sol.sol(5.0),
    }


def main():
    sections = {
        "ch01": ch01(), "ch02": ch02(), "ch03": ch03(), "ch04": ch04(),
        "ch06": ch06(), "ch07": ch07(),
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
