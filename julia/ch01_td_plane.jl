# 迹-行列式平面临界点分类图（第 1 章；对应已删除的 python/ch01_td_plane.py）。
# 输出：images/td-plane.svg。
# 运行（仓库根目录）：julia --project julia/ch01_td_plane.jl

using CairoMakie
using Dynamics

const COLORS = (
    saddle="#f5ecd4",       # 鞍点
    stable_node="#cfe0ef",  # 稳定结点
    stable_focus="#9dc2de", # 稳定焦点
    unstable_node="#f4d2c6",# 不稳定结点
    unstable_focus="#e3a48f",# 不稳定焦点
)

function create_td_plane_plot()
    TT, DD = gen_mesh((-4.0, 4.0, -3.0, 5.0), 600)
    parabola = TT .^ 2 ./ 4
    upper = DD .> 0

    r1 = upper .& (TT .< 0) .& (DD .> parabola)  # 稳定结点
    r2 = upper .& (TT .< 0) .& (DD .< parabola)  # 稳定焦点
    r3 = upper .& (TT .> 0) .& (DD .> parabola)  # 不稳定结点
    r4 = upper .& (TT .> 0) .& (DD .< parabola)  # 不稳定焦点
    code = ifelse.(r1, 1, ifelse.(r2, 2, ifelse.(r3, 3, ifelse.(r4, 4, 0))))  # 0 鞍点

    band_colors = [COLORS.saddle, COLORS.stable_node, COLORS.stable_focus,
                   COLORS.unstable_node, COLORS.unstable_focus]

    fig = Figure(size=(540, 460))
    ax = Axis(fig[1, 1])

    contourf!(ax, TT, DD, Float64.(code); levels=-0.5:1.0:4.5, colormap=band_colors)

    T = range(-4, 4; length=600)
    lines!(ax, T, T .^ 2 ./ 4; color="#222222", linewidth=1.4)
    hlines!(ax, [0.0]; color="#222222", linewidth=1.4)
    vlines!(ax, [0.0]; color="#222222", linewidth=0.9, linestyle=:dash)

    # 区域标签：位置手工调过，避开曲线与坐标轴
    text!(ax, -2.45, 3.30; text="stable node", align=(:center, :center), fontsize=8.5, color="#14304a")
    text!(ax, -2.05, 0.30; text="stable focus", align=(:center, :center), fontsize=8.5, color="#14304a")
    text!(ax, 2.45, 3.30; text="unstable node", align=(:center, :center), fontsize=8.5, color="#5c2416")
    text!(ax, 2.05, 0.30; text="unstable focus", align=(:center, :center), fontsize=8.5, color="#5c2416")
    text!(ax, 0.0, -1.7; text="saddle", align=(:center, :center), fontsize=8.5, color="#4a3c10")

    # 中心：纵轴上 D>0 的一段，用圆点标出并加引线说明
    scatter!(ax, [0.0], [1.6]; color="#222222", markersize=6)
    lines!(ax, [0.0, 0.55], [1.6, 2.15]; color="#444444", linewidth=0.7)
    text!(ax, 0.6, 2.15; text="center", align=(:left, :center), fontsize=8.5, color="#1a1a1a")

    xlims!(ax, -4, 4)
    ylims!(ax, -3, 5)
    ax.xlabel = "T = tr(A)"
    ax.ylabel = "D = det(A)"
    ax.xticks = -4:2:4
    ax.yticks = -2:2:4

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_td_plane_plot()
    return fig, Dynamics.save(fig, "td-plane")
end

main()
