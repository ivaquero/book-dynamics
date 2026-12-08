# Hopf 分岔：μ 变号时稳定焦点转为极限环
# 原脚本为动画，此处取 5 个代表性 μ 的静态快照
# 运行（仓库根目录）：julia --project julia/ch04_bif_hopf.jl
# 输出：images/bif-hopf.svg

using CairoMakie
using Dynamics

const MUS = (-0.8, -0.4, 0.0, 0.4, 0.8)

function create_hopf_plot()
    fig = Figure(size=(1000, 380))
    axs = [Axis(fig[1, i]; title="μ = $mu", xlabel="x", ylabel="y")
           for (i, mu) in enumerate(MUS)]

    for (ax, mu) in zip(axs, MUS)
        traj, _ = solve_traj(hopf, [1.0, 0.0], (mu=mu,), (0.0, 200.0), 4000)
        lines!(ax, traj[1, :], traj[2, :]; color=:blue, linewidth=0.6)
    end

    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_hopf_plot()
    return fig, Dynamics.save(fig, "bif-hopf")
end

main()
