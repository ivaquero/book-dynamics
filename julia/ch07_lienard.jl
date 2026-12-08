# Liénard 系统：μ 变化时极限环的诞生
# 运行（仓库根目录）：julia --project julia/ch07_lienard.jl
# 输出：images/lienard.svg
#
# python 侧为 50 帧动画（μ = 0, 0.1, …, 4.9）；μ=0 时右端含 -x/μ 奇点，
# 且 CairoMakie 无动画后端，此处取 6 个代表性 μ 的静态快照。

using CairoMakie
using Dynamics

const MU_VALUES = (0.5, 1.0, 2.0, 3.0, 4.0, 5.0)

function create_lienard_plot()
    fig = Figure(size=(780, 520))
    ax = Axis(fig[1, 1]; xlabel="x", ylabel="y", title="Liénard System",
              limits=((-1.5, 1.5), (-5.0, 5.0)))

    for μ in MU_VALUES
        traj, _ = solve_traj(lienard, [1.0, 0.0], (mu=μ,), (0.0, 20.0), 10001)
        lines!(ax, traj[1, :], traj[2, :]; linewidth=0.8, label="μ = $μ")
    end
    axislegend(ax; position=:rt)

    return fig
end

function main()
    book_theme!()
    fig = create_lienard_plot()
    return fig, Dynamics.save(fig, "lienard")
end

main()
