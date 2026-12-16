# 步长对 Euler 轨迹的影响（Lotka-Volterra 默认系数）
# 运行（仓库根目录）：julia --project julia/ch02/ch02_growth_rate.jl
# 输出：images/growth-rate.png

using CairoMakie
using Dynamics

function create_growth_rate_comparison_plot()
    xy_range = (0.0, 100.0, 0.0, 100.0)
    X, Y = gen_mesh(xy_range, 15)
    U, V = lotka_volterra((X, Y), 0.0)  # 两参数便捷形式用 python 默认系数

    step_sizes = (0.01, 0.1)
    u0 = [80.0, 60.0]
    n_steps = 10000
    p = (a=0.5, b=0.01, c=0.2, d=0.005)

    fig = Figure(size=(780, 380))
    axs = [Axis(fig[1, i]; title="δt = $step") for (i, step) in enumerate(step_sizes)]

    for (ax, step) in zip(axs, step_sizes)
        traj, _ = euler_fixed(lotka_volterra, u0, p, step, n_steps)
        scatter!(ax, traj[1, :], traj[2, :]; markersize=1.5, color="#1f77b4")
        vector_field!(ax, X, Y, U, V)
    end

    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_growth_rate_comparison_plot()
    return fig, Dynamics.save(fig, "growth-rate")
end

main()
