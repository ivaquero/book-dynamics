# 第 13 章：恒定外加电流下的 FHN 神经元（0.01 与 0.2）
# 运行（仓库根目录）：julia --project julia/ch13/ch13_fhn2.jl
# 输出：images/fhn-constant.png

using CairoMakie
using Dynamics

function run_fhn(I; h=0.01, n=400)
    p = (I_ext=I, a=0.1, gamma=1.0, epsilon=0.01)
    traj, times = euler_fixed(FHN, [0.0, 0.0], p, h, n)
    return traj[1, :], fill(Float64(I), n), times
end

function panel!(fig, pos, I)
    v, i_ext, times = run_fhn(I)
    ax = Axis(fig[pos...]; xlabel="t", limits=(nothing, nothing, -0.35, 1.0),
              title="constant I_ext = $I")
    lines!(ax, times, v; label="neuron")
    lines!(ax, times, i_ext; color=:red, label="flow")
    axislegend(ax; position=:lt)
    return ax
end

function main()
    book_theme!()
    fig = Figure(size=(700, 320))
    panel!(fig, (1, 1), 0.01)
    panel!(fig, (1, 2), 0.2)
    fig, Dynamics.save(fig, "fhn-constant")
end

main()
