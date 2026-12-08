# Belousov–Zhabotinsky 振荡反应：三种物质浓度时间序列
# 运行（仓库根目录）：julia --project julia/ch08_osl_bz.jl
# 输出：images/reaction-bz.svg
# 注：该刚性系统 dy/dt 量级达 10³，书中教学 RK4 不适用；
# 使用 DifferentialEquations 的刚性求解器。

using CairoMakie
using Dynamics
import DifferentialEquations as DE

function main()
    book_theme!()
    p = (q=3.1746e-5, f=1.0, eps=0.0099, delta=2.4802e-5)
    ts = range(0.0, 50.0; length=10000)
    prob = DE.ODEProblem((u, par, t) -> bz_reaction(u, par, t),
                         [0.0, 0.0, 0.1], (0.0, 50.0), p)
    sol = DE.solve(prob, DE.Rosenbrock23(); saveat=ts, reltol=1e-8, abstol=1e-10)
    traj = reduce(hcat, sol.u)

    fig = Figure(size=(1050, 300))
    labels = ("HBrO₂", "Br⁻", "Ce⁴⁺")
    colors = (:blue, :red, :magenta)
    for i in 1:3
        ax = Axis(fig[1, i]; xlabel="t", ylabel="relative concentration of $(labels[i])")
        lines!(ax, ts, traj[i, :]; color=colors[i])
    end
    return fig, Dynamics.save(fig, "reaction-bz")
end

main()
