# 第 13 章：两个电阻耦合的 FHN 神经元，短脉冲只加在第一个上
# 运行（仓库根目录）：julia --project julia/ch13/ch13_fhn_coupled.jl
# 输出：images/fhn-coupled.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    h = 0.01
    n = 400
    f = pulsed_FHN_coupled(1.0, 1.2, 0.025)
    traj, times = euler_fixed(f, [0.0, 0.0, 0.0, 0.0], NamedTuple(), h, n)
    i_ext = [1.0 <= t <= 1.2 ? 0.025 : 0.0 for t in times]

    fig = Figure(size=(600, 330))
    ax = Axis(fig[1, 1]; xlabel="t", limits=(nothing, nothing, -0.35, 1.0), title="2 connected neurons")
    lines!(ax, times, traj[1, :]; label="neuron 1")
    lines!(ax, times, traj[3, :]; label="neuron 2")
    lines!(ax, times, i_ext; label="power surge")
    axislegend(ax; position=:lt)

    fig, Dynamics.save(fig, "fhn-coupled")
end

main()
