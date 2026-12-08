# Lotka-Volterra 相图与种群时间序列
# 运行（仓库根目录）：julia --project julia/ch02_lotka_volterra.jl
# 输出：images/lotka-volterra.svg

using CairoMakie
using Dynamics

const COEFS = (a=1.0, b=0.7, c=0.35, d=1.0)
const XY_RANGE = (0.0, 5.0, 0.0, 10.0)
const TSPAN = (0.0, 100.0)

function solve_trajectory(u0; coefs=COEFS, n_points=1000)
    return solve_traj(lotka_volterra, Float64.(collect(u0)), coefs, TSPAN, n_points)
end

function create_lotka_volterra_plot()
    X, Y = gen_mesh(XY_RANGE, 20)
    U, V = lotka_volterra((X, Y), COEFS, 0.0)
    x_eq, y_eq = COEFS.c / COEFS.d, COEFS.a / COEFS.b

    fig = Figure(size=(820, 380))
    ax1 = Axis(fig[1, 1]; xlabel="Number of Preys", ylabel="Number of Predators")
    ax2 = Axis(fig[1, 2]; xlabel="Time", ylabel="Population")

    vector_field!(ax1, X, Y, U, V)

    # python 侧 autumn_r(linspace(1, 5, 5))：cmap 输入被裁剪到 [0, 1]，
    # 因此 5 条轨迹在 matplotlib 中同为红色（autumn_r(1) = red）。
    for v in range(1, 5; length=5)
        z = (v * x_eq, v * y_eq)
        traj, _ = solve_trajectory(z)
        lines!(ax1, traj[1, :], traj[2, :]; color="#ff0000",
               label="X0=($(round(Int, z[1])), $(round(Int, z[2])))")
    end
    xlims!(ax1, XY_RANGE[1], XY_RANGE[2])
    ylims!(ax1, XY_RANGE[3], XY_RANGE[4])
    axislegend(ax1; position=:rt)

    traj, ts = solve_trajectory((10, 5))
    lines!(ax2, ts, traj[1, :]; color="#1f77b4", label="Preys")
    lines!(ax2, ts, traj[2, :]; color="#ff7f0e", label="Predators")
    xlims!(ax2, TSPAN[1], TSPAN[2])
    axislegend(ax2; position=:rt)

    return fig, (ax1, ax2)
end

function main()
    book_theme!()
    fig, _ = create_lotka_volterra_plot()
    return fig, Dynamics.save(fig, "lotka-volterra")
end

main()
