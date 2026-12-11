# Hopf 分岔示意图双面板：左（超临界）r=0 先实后虚 + 实线 sqrt 分支；
# 右 r=0 先虚后实 + 虚线 sqrt 分支
# 复现 images/bif-hopf.png 原图（黑白线稿，箭头轴）
# 运行（仓库根目录）：julia --project julia/ch05_bif_hopf.jl
# 输出：images/bif-hopf.svg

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

function draw_panel!(fig, col; neg_style, pos_style, branch_ls)
    ax = Axis(fig[1, col]; limits = ((-0.78, 1.32), (-0.62, 1.45)))
    hidedecorations!(ax)
    ax.leftspinevisible = ax.rightspinevisible = ax.topspinevisible = ax.bottomspinevisible = false

    axis_arrow!(ax, (-0.6, -0.34), (-0.6, 1.34); head = 0.06)
    axis_arrow!(ax, (-0.6, -0.34), (1.24, -0.34))
    text!(ax, Point2f(-0.52, 1.26); text = "r", fontsize = 17)
    text!(ax, Point2f(1.2, -0.4); text = "μ", fontsize = 17,
          align = (:center, :top))

    # 零刻度
    lines!(ax, [-0.6, -0.55], [0.0, 0.0]; color = :black, linewidth = 1.1)
    text!(ax, Point2f(-0.63, 0.0); text = "0", fontsize = 15, align = (:right, :center))
    lines!(ax, [0.0, 0.0], [-0.34, -0.29]; color = :black, linewidth = 1.1)
    text!(ax, Point2f(0.0, -0.4); text = "0", fontsize = 15, align = (:center, :top))

    # 平凡分支 r = 0：负侧与正侧实虚互换
    lines!(ax, [-0.55, 0.0], [0.0, 0.0]; color = :black, linewidth = 1.5,
           linestyle = neg_style)
    lines!(ax, [0.0, 1.18], [0.0, 0.0]; color = :black, linewidth = 1.5,
           linestyle = pos_style)

    # 周期分支 r = √μ（μ > 0，线型随面板）
    mu = range(0.015, 1.15; length = 150)
    lines!(ax, mu, sqrt.(mu); color = :black, linewidth = 1.5, linestyle = branch_ls)

    return ax
end

function main()
    book_theme!()
    fig = Figure(size = (820, 350))

    # 左面板：r=0 左实右虚，sqrt 分支实线（超临界）
    draw_panel!(fig, 1; neg_style = :solid, pos_style = :dash, branch_ls = :solid)
    # 右面板：r=0 左虚右实，sqrt 分支虚线（复刻原图笔样）
    draw_panel!(fig, 2; neg_style = :dash, pos_style = :solid, branch_ls = :dash)

    return fig, Dynamics.save(fig, "bif-hopf")
end

main()
