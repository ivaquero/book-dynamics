# 同宿分岔：C 从负到正扫过时轨迹形态的变化
# 运行（仓库根目录）：julia --project julia/ch06_bif_homoclinic.jl
# 输出：images/bif-homoclinic.svg
#
# python 侧为 40 帧动画；CairoMakie 无动画后端，取 5 个代表性 C 的静态快照。

using CairoMakie
using Dynamics

const C_VALUES = (-0.2, -0.1, 0.0, 0.1, 0.19)

function create_homoclinic_plot()
    fig = Figure(size=(780, 500))
    ax = Axis(fig[1, 1]; xlabel="x", ylabel="y", title="Homoclinic Bifurcation",
              limits=((-1.25, 1.25), (-1.0, 1.0)))

    for C in C_VALUES
        traj, _ = solve_traj(homoclinic, [1.0, 0.0], (C=C,), (0.0, 200.0), 20001)
        lines!(ax, traj[1, :], traj[2, :]; linewidth=0.8, label="C = $C")
    end
    axislegend(ax; position=:rt)

    return fig
end

function main()
    book_theme!()
    fig = create_homoclinic_plot()
    return fig, Dynamics.save(fig, "bif-homoclinic")
end

main()
