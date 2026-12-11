# SNIC 示意图（θ-γ 平面）：θ=0 红色虚线平凡分支、θ=±θ* 蓝色点线周期分支（中段断开）、
# 红色实/虚 S 形连接弧
# 复现 images/bif-snic.png 原图版式
# 运行（仓库根目录）：julia --project julia/ch05_bif_snic.jl
# 输出：images/bif-snic.svg

using CairoMakie
using Dynamics

function axis_arrow!(ax, from, to; color = :black, lw = 1.2, head = 0.16)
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

# 三次 Bézier 采样，返回 (xs, ys)
function bez(p0, p1, p2, p3, n = 60)
    ts = range(0, 1; length = n)
    pts = map(ts) do t
        s = 1 - t
        (s^3 * p0[1] + 3s^2 * t * p1[1] + 3s * t^2 * p2[1] + t^3 * p3[1],
         s^3 * p0[2] + 3s^2 * t * p1[2] + 3s * t^2 * p2[2] + t^3 * p3[2])
    end
    return first.(pts), last.(pts)
end

function main()
    book_theme!()
    fig = Figure(size = (580, 430))
    ax = Axis(fig[1, 1]; limits = ((-4.9, 5.15), (-2.5, 2.75)))
    hidedecorations!(ax)
    ax.leftspinevisible = ax.rightspinevisible = ax.topspinevisible = ax.bottomspinevisible = false

    TS = 1.62   # 周期分支高度 θ*

    # 蓝点线：θ=±θ* 两段（中段 [-1.9, 0.4] 留缺口）
    for sgn in (+1, -1)
        for (a, b) in ((-4.4, -1.9), (0.4, 4.4))
            lines!(ax, [a, b], sgn * [TS, TS]; color = :steelblue,
                   linewidth = 2.4, linestyle = :dot)
        end
    end

    # γ 轴黑细线 + 红色虚线叠加（θ=0 平凡分支）
    lines!(ax, [-4.5, 4.5], [0, 0]; color = :gray30, linewidth = 1.0)
    lines!(ax, [-4.45, 4.5], [0, 0]; color = :crimson, linewidth = 2.4,
           linestyle = :dash)

    # 红色实线弧：上蓝线右端 (0.4, θ*) 向左下弯至折返点 (-1.6, 0)
    x1, y1 = bez((0.4, TS), (0.12, 1.06), (-0.55, 0.86), (-1.25, 0.55))
    x2, y2 = bez((-1.25, 0.55), (-1.52, 0.34), (-1.62, 0.2), (-1.58, 0.02))
    lines!(ax, [x1; x2[2:end]], [y1; y2[2:end]]; color = :crimson, linewidth = 2.4)

    # 红色虚线弧：折返点向右下 S 形接至下蓝线右端 (0.4, -θ*)
    x3, y3 = bez((-1.58, -0.02), (-1.55, -0.3), (-1.35, -0.55), (-1.0, -0.78))
    x4, y4 = bez((-1.0, -0.78), (-0.35, -1.15), (0.05, -1.32), (0.4, -TS))
    lines!(ax, [x3; x4[2:end]], [y3; y4[2:end]]; color = :crimson, linewidth = 2.4,
           linestyle = :dash)

    # 十字箭头轴
    axis_arrow!(ax, (0, -2.1), (0, 2.42))
    axis_arrow!(ax, (-4.5, 0), (4.62, 0))
    text!(ax, Point2f(-0.32, 2.1); text = "θ", fontsize = 19,
          align = (:right, :bottom))
    text!(ax, Point2f(4.5, -0.2); text = "γ", fontsize = 19,
          align = (:center, :top))

    return fig, Dynamics.save(fig, "bif-snic")
end

main()
