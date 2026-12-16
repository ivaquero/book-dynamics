# Logistic 方程：不同初值的增长曲线
# 运行（仓库根目录）：julia --project julia/ch02/ch02_logistic_eq.jl
# 输出：images/logistic-eq.png

using CairoMakie
using Dynamics

const TRAJ_COLORS = ("#1f77b4", "#ff7f0e", "#2ca02c")

function create_logistic_equation_plot()
    x_inits = (1, 50, 200)
    tspan = (0.0, 200.0)
    p = (r=0.05, K=100.0)

    fig = Figure(size=(540, 420))
    ax = Axis(fig[1, 1]; xlabel="Time", ylabel="X", title="The Logistics Equation")

    for (x0, color) in zip(x_inits, TRAJ_COLORS)
        traj, ts = solve_traj(logistic_eq, [Float64(x0)], p, tspan, 1000)
        lines!(ax, ts, traj[1, :]; label="X = $x0", color)
    end
    axislegend(ax; position=:rb)

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_logistic_equation_plot()
    return fig, Dynamics.save(fig, "logistic-eq")
end

main()
