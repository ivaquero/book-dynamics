# SNIC 分岔：μ 跨越临界值时极限环的出现
# 原脚本为动画，此处取 5 个代表性 μ 的静态快照
# 运行（仓库根目录）：julia --project julia/ch05_bif_snic.jl
# 输出：images/bif-snic.svg

using CairoMakie
using Dynamics

const MUS = (-2.0, -1.0, -0.5, 0.0, 0.5)

function create_snic_plot()
    fig = Figure(size=(1000, 380))
    axs = [Axis(fig[1, i]; title="μ = $mu", xlabel="x", ylabel="y")
           for (i, mu) in enumerate(MUS)]

    for (ax, mu) in zip(axs, MUS)
        traj, _ = solve_traj(snic, [0.5, 0.0], (mu=mu,), (0.0, 200.0), 4000)
        lines!(ax, traj[1, :], traj[2, :]; color=:red, linewidth=0.6)
    end

    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_snic_plot()
    return fig, Dynamics.save(fig, "bif-snic")
end

main()
