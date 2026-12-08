# clarinet 螺旋焦点轨迹（第 1 章；对应已删除的 python/ch01_spiral.py）。
# 运行（仓库根目录）：julia --project julia/ch01_spiral.jl

using CairoMakie
using Dynamics

function create_spiral_plot()
    fig = Figure(resolution=(480, 400))
    ax = Axis(fig[1, 1])

    for (xy_init, step_size, period) in zip((([0, 0.1], [1.2, 1.2])), (0.1, 0.1), (150, 80))
        traj, _ = euler_fixed(clarinet, xy_init, (a=1,), step_size, period)
        lines!(ax, traj[1, :], traj[2, :])
    end
    xlims!(ax, -2, 2)

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_spiral_plot()
    return fig, Dynamics.save(fig, "spiral-focus")
end

main()
