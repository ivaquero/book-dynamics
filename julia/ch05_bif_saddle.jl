# 鞍结分岔示意图：x = ±√μ 上实下虚、箭头轴 L 形版式
# 复现 images/bif-saddle.png 原图（黑白线稿，无外框无网格）
# 运行（仓库根目录）：julia --project julia/ch05_bif_saddle.jl
# 输出：images/bif-saddle.svg

using CairoMakie
using Dynamics

function axis_arrow!(ax, from, to; color = :black, lw = 1.2, head = 0.09)
    lines!(ax, [from[1], to[1]], [from[2], to[2]]; color, linewidth = lw)
    dx, dy = to[1] - from[1], to[2] - from[2]
    L = hypot(dx, dy); ux, uy = dx / L, dy / L
    ca, sa = cosd(22), sind(22)
    for s in (+1, -1)
        wx = to[1] - head * (ux * ca - s * uy * sa)
        wy = to[2] - head * (uy * ca + s * ux * sa)
        lines!(ax, [to[1], wx], [to[2], wy]; color, linewidth = lw)
    end
end

function main()
    book_theme!()
    fig = Figure(size = (440, 480))
    ax = Axis(fig[1, 1]; limits = ((-0.62, 1.35), (-1.38, 1.28)))
    hidedecorations!(ax)
    ax.leftspinevisible = ax.rightspinevisible = ax.topspinevisible = ax.bottomspinevisible = false

    # 轴：左侧纵轴（x）+ 底部横轴（μ），带箭头
    axis_arrow!(ax, (-0.45, -1.1), (-0.45, 1.16))
    axis_arrow!(ax, (-0.45, -1.1), (1.27, -1.1))
    text!(ax, Point2f(-0.38, 1.08); text = "x", fontsize = 18)
    text!(ax, Point2f(1.22, -1.17); text = "μ", fontsize = 18,
          align = (:center, :top))

    # 零刻度短线与标签
    lines!(ax, [-0.45, -0.4], [0.0, 0.0]; color = :black, linewidth = 1.1)
    text!(ax, Point2f(-0.48, 0.0); text = "0", fontsize = 16, align = (:right, :center))
    lines!(ax, [0.0, 0.0], [-1.1, -1.05]; color = :black, linewidth = 1.1)
    text!(ax, Point2f(0.0, -1.16); text = "0", fontsize = 16, align = (:center, :top))

    # 分岔曲线：上支实线、下支虚线
    mu = range(0.02, 1.06; length = 160)
    lines!(ax, mu, sqrt.(mu); color = :black, linewidth = 1.5)
    lines!(ax, mu, .-sqrt.(mu); color = :black, linewidth = 1.5, linestyle = :dash)

    return fig, Dynamics.save(fig, "bif-saddle")
end

main()
