# 帐篷映射 f_t(x) 示意图（μ=2 满幅帐篷）：折线 + 无框轴 + μ/2 顶标
# 运行（仓库根目录）：julia --project julia/ch10/ch10_map_tent_plot.jl
# 输出：images/tent.png

using CairoMakie
using Dynamics

function main()
    book_theme!()

    fig = Figure(size=(480, 400))
    ax = Axis(fig[1, 1]; limits=((-0.07, 1.12), (-0.16, 1.18)))
    hidedecorations!(ax)
    ax.leftspinevisible = ax.rightspinevisible = false
    ax.topspinevisible = ax.bottomspinevisible = false

    # 轴：左竖线 + 底横线（原图无箭头）
    lines!(ax, [0.0, 0.0], [-0.01, 1.12]; color=:black, linewidth=1.3)
    lines!(ax, [-0.01, 1.04], [0.0, 0.0]; color=:black, linewidth=1.3)

    # 帐篷折线（μ = 2）
    lines!(ax, [0.0, 0.5], [0.0, 1.0]; color=:black, linewidth=1.7)
    lines!(ax, [0.5, 1.0], [1.0, 0.0]; color=:black, linewidth=1.7)

    # 标签
    text!(ax, Point2f(0.012, 1.055); text="μ / 2", fontsize=17,
        align=(:left, :bottom))
    text!(ax, Point2f(-0.05, 0.52); text="T", fontsize=18,
        align=(:center, :center), rotation=pi / 2)
    text!(ax, Point2f(-0.015, -0.02); text="0", fontsize=15,
        align=(:right, :top))
    text!(ax, Point2f(1.04, -0.02); text="1", fontsize=15,
        align=(:center, :top))
    text!(ax, Point2f(0.5, -0.095); text="x", fontsize=17,
        align=(:center, :top))

    return fig, Dynamics.save(fig, "tent")
end

main()
