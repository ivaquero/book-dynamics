# 单簧管哨片吸引子：多初值轨迹随参数 a 变化
# python 原脚本为动画，此处取 4 个代表性 a 的静态快照
# 运行（仓库根目录）：julia --project julia/ch08/ch08_att_clarinet.jl
# 输出：images/attr-clarinet.png

using CairoMakie
using Dynamics

const A_VALUES = (1.9, 1.2, 0.5, 0.1)

function initial_conditions(n_angles=5, outer=1.5, inner=0.05)
    pts = Float64[]
    for θ in range(0, 2π; length=n_angles)
        push!(pts, outer * cos(θ), outer * sin(θ), inner * cos(θ), inner * sin(θ))
    end
    return [(pts[i], pts[i + 1]) for i in firstindex(pts):2:(lastindex(pts) - 1)]
end

function create_clarinet_plot()
    fig = Figure(size=(1000, 360))
    axs = [Axis(fig[1, i]; title="a = $a", xlabel="x", ylabel="y",
                limits=(-2, 2, -1, 1)) for (i, a) in enumerate(A_VALUES)]
    colors = cgrad(:viridis, 10)
    for (ax, a) in zip(axs, A_VALUES)
        for (k, u0) in enumerate(initial_conditions())
            traj, = solve_traj(clarinet, collect(u0), (a=a,), (0.0, 10.0), 500)
            lines!(ax, traj[1, :], traj[2, :]; color=colors[k], linewidth=0.6)
        end
    end
    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_clarinet_plot()
    return fig, Dynamics.save(fig, "attr-clarinet")
end

main()
