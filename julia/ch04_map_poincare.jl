# 庞加莱截面主图：poincare_derivatives 的轨迹在 (x, y) 平面上的投影
# 运行（仓库根目录）：julia --project julia/ch04_map_poincare.jl
# 输出：images/poincare-sec.svg

using CairoMakie
using Dynamics

function create_poincare_plot()
    traj, _ = solve_traj(poincare_derivatives, [1.0, 0.0], NamedTuple(),
                         (0.0, 16π), 10001)

    fig = Figure(size=(700, 460))
    ax = Axis(fig[1, 1]; xlabel="x", ylabel="y",
              limits=((-0.5, 1.5), (-0.5, 0.5)))
    lines!(ax, traj[1, :], traj[2, :]; color=:red)

    return fig
end

function main()
    book_theme!()
    fig = create_poincare_plot()
    return fig, Dynamics.save(fig, "poincare-sec")
end

main()
