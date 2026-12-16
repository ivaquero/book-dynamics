# 第 13 章：FHN 神经元对短脉冲电流的响应（0.01 与 0.03）
# 运行（仓库根目录）：julia --project julia/ch13/ch13_fhn.jl
# 输出：images/fhn-pulse.png

using CairoMakie
using Dynamics

function run_fhn(start, stop, recover; h=0.01, n=400)
    f = pulsed_FHN(start, stop, recover)
    traj, times = euler_fixed(f, [0.0, 0.0], NamedTuple(), h, n)
    i_ext = [start <= t <= stop ? recover : 0.0 for t in times]
    return traj[1, :], i_ext, times
end

function panel!(fig, pos, recover; start=1.0, stop=1.2)
    v, i_ext, times = run_fhn(start, stop, recover)
    ax = Axis(fig[pos...]; xlabel="t", limits=(nothing, nothing, -0.35, 1.0),
              title="I_ext = $recover from 1 to 1.20s")
    lines!(ax, times, v; label="neuron")
    lines!(ax, times, i_ext; color=:red, label="power surge")
    axislegend(ax; position=:lt)
    return ax
end

function main()
    book_theme!()
    fig = Figure(size=(700, 320))
    panel!(fig, (1, 1), 0.01)
    panel!(fig, (1, 2), 0.03)
    fig, Dynamics.save(fig, "fhn-pulse")
end

main()
