# 相异实特征值三情形相图
# 面板：a 鞍点（λ 异号）、b 不稳定结点（λ 皆正）、c 稳定结点（λ 皆负）。
# 运行（仓库根目录）：julia --project julia/ch01_eigen_real_distinct.jl
# 输出：images/eigen-real-distinct.svg

using CairoMakie
using Dynamics

const FIELD_COLOR = "#4c72b0"          # 与旧图 matplotlib quiver 默认蓝一致
const TRAJ_COLORS = ("#d62728", "#f28e2b", "#e6b800", "#d62728")
const EIG_UNSTABLE = "#8b1a1a"         # 不稳定特征方向：暗红
const EIG_STABLE = "#806000"           # 稳定特征方向：暗黄

function base_panel!(ax, coefs)
    ax.xgridvisible = false
    ax.ygridvisible = false
    X, Y = gen_mesh((-3.5, 3.5, -3.5, 3.5), 15)
    p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
    u, v = derivatives((X, Y), p)
    vector_field!(ax, X, Y, u, v; color=FIELD_COLOR, shaftwidth=0.4, tipwidth=0.8, tiplength=2.0)
    hlines!(ax, [0.0]; color=:black, linewidth=0.6)
    vlines!(ax, [0.0]; color=:black, linewidth=0.6)
    text!(ax, 3.45, 0.05; text="x", align=(:right, :bottom), fontsize=11)
    text!(ax, 0.1, 3.45; text="y", align=(:left, :top), fontsize=11)
    ax.xticks = -3:3
    ax.yticks = -3:3
    xlims!(ax, -3.5, 3.5)
    ylims!(ax, -3.5, 3.5)
    return ax
end

function eigendirs!(ax; x=EIG_UNSTABLE, y=EIG_STABLE)
    lines!(ax, [-3.5, 3.5], [0, 0]; color=x, linewidth=0.8)
    lines!(ax, [0, 0], [-3.5, 3.5]; color=y, linewidth=0.8)
    return ax
end

function traj!(ax, coefs, u0, tspan; color)
    p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
    sol, _ = solve_traj(derivatives, collect(u0), p, tspan, 4000)
    lines!(ax, sol[1, :], sol[2, :]; color, linewidth=0.8)
    return ax
end

function panel_label!(fig, i, s)
    Label(fig[1, i]; text=s, fontsize=17, font=:bold, tellwidth=false,
            halign=:left, valign=:bottom)
    return fig
end

function create_plot()
    fig = Figure(size=(780, 325))
    axs = [Axis(fig[2, i]; aspect=DataAspect()) for i in 1:3]

    # a：鞍点 λ = (1, -1)，轨线 xy = C（积分区间放宽，双曲线贯穿整个画框）
    saddle = (1, 0, 0, -1)
    base_panel!(axs[1], saddle)
    eigendirs!(axs[1])
    for (u0, c) in zip([(2.2, 3.0), (-2.2, -3.0), (2.2, -3.0), (-2.2, 3.0)], TRAJ_COLORS)
        traj!(axs[1], saddle, u0, (-5.0, 5.0); color=c)
    end

    # b：不稳定结点 λ = (1, 2)，轨线 y = C x²（一陡一缓两族）
    unode = (1, 0, 0, 2)
    base_panel!(axs[2], unode)
    eigendirs!(axs[2])
    for (u0, c) in zip([(0.25, 0.06), (-0.25, 0.06), (0.3, 0.015), (-0.3, 0.015)], TRAJ_COLORS)
        traj!(axs[2], unode, u0, (0.0, 4.0); color=c)
    end

    # c：稳定结点 λ = (-1, -2)，轨线 y = C x²，时间反向（上陡下缓，同原图配色）
    snode = (-1, 0, 0, -2)
    base_panel!(axs[3], snode)
    eigendirs!(axs[3])
    for (u0, c) in zip([(2.2, 2.6), (-2.2, 2.6), (3.0, -0.9), (-3.0, -0.9)], TRAJ_COLORS)
        traj!(axs[3], snode, u0, (0.0, 3.5); color=c)
    end

    for (i, s) in enumerate(("a", "b", "c")); panel_label!(fig, i, s); end
    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_plot()
    return fig, Dynamics.save(fig, "eigen-real-distinct")
end

main()
