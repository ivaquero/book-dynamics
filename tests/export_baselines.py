"""导出 ch01 数值基线，供 julia/Dynamics 契约测试比对。

运行（仓库根目录）：
    .venv/Scripts/python.exe tests/export_baselines.py

产出 julia/Dynamics/test/baselines/ch01.jl（Julia 字面量 NamedTuple）。
双轨迁移期间每迁一章，在此追加对应章节的基线条目。
"""

import sys
from pathlib import Path

import numpy as np
from scipy import linalg

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from python.dynamics.integrators import euler_fixed
from python.dynamics.plotting import derivatives
from python.dynamics.systems import clarinet, collins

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


def main():
    sections = {"ch01": ch01()}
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
