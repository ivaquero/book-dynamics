# Holling-Tanner 捕食-被捕食系统：时间序列与相图
# 运行（仓库根目录）：julia --project julia/ch02/ch02_holling_tanner.jl
# 输出：images/holling-tanner.png

using CairoMakie
using Dynamics

function create_holling_tanner_plot()
    tspan = (0.0, 200.0)
    p = (K=7.0, α=6 / 7, c=0.2)
    traj, ts = solve_traj(Holling_Tanner, [7.0, 0.1], p, tspan, 1000)
    # traj 为 2×1000：第 1 行猎物，第 2 行捕食者

    fig = Figure(size=(780, 340))
    ax1 = Axis(fig[1, 1]; xlabel="Time", title="Time Series")
    ax2 = Axis(fig[1, 2]; xlabel="x", ylabel="y", title="Phase Portrait")

    lines!(ax1, ts, traj[1, :]; color=:red, label="prey")
    lines!(ax1, ts, traj[2, :]; color=:blue, label="predator")
    axislegend(ax1; position=:rt)

    lines!(ax2, traj[1, :], traj[2, :]; color=:blue)

    return fig, (ax1, ax2)
end

function main()
    book_theme!()
    fig, _ = create_holling_tanner_plot()
    return fig, Dynamics.save(fig, "holling-tanner")
end

main()
