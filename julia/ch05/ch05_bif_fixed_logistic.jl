# 逻辑斯蒂增长的不动点：f(X) = 4h u(1-u) 过零点 0（不稳定）与 k（稳定），
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_fixed_logistic.jl
# 输出：images/bif-fixed-logistic.png

using CairoMakie
using Dynamics

function schematic_axis(W, H)
    fig = Figure(size=(W, H); backgroundcolor=:transparent, figure_padding=0)
    ax = Axis(fig[1, 1]; backgroundcolor=:transparent,
        limits=(0, W, 0, H), aspect=DataAspect(),
        xgridvisible=false, ygridvisible=false,
        xticksvisible=false, yticksvisible=false,
        xticklabelsvisible=false, yticklabelsvisible=false,
        xlabelvisible=false, ylabelvisible=false,
        leftspinevisible=false, rightspinevisible=false,
        topspinevisible=false, bottomspinevisible=false)
    ax.xminorticksvisible[] = false
    ax.yminorticksvisible[] = false
    return fig, ax
end

# 开口 V 形箭头的流向线（绿色）
function open_arrow!(ax, tail, tip; color="#00a551", lw=5.0, headlen=44.0,
    halfwidth=14.5)
    d = tip .- tail
    u = d ./ hypot(d[1], d[2])
    n = (-u[2], u[1])
    base = tip .- headlen .* u
    lines!(ax, [Point2f(tail), Point2f(tip)]; color=color, linewidth=lw,
        linecap=:butt)
    linesegments!(ax,
        Point2f[base .+ halfwidth .* n, tip, tip, base .- halfwidth .* n];
        color=color, linewidth=lw, linecap=:butt)
end

function create_logistic_fixed_plot()
    W, H = 1136, 568
    fig, ax = schematic_axis(W, H)
    Y(y) = H - y
    C_DARK, C_RED, C_GREEN = "#231f20", "#ec1c24", "#00a551"
    o_x, k_x = 235.0, 826.0
    S, A = 591.0, 290.0
    yaxis = 380.0

    # 坐标轴
    lines!(ax, [28, 1067], [Y(yaxis), Y(yaxis)]; color=C_DARK, linewidth=1.3)
    lines!(ax, [o_x, o_x], [Y(126), Y(506)]; color=C_DARK, linewidth=1.3)

    # 抛物形曲线 f(X) = 4 A u (1 - u)，u = (X - 0)/k
    xs = collect(range(173.0, 886.0; length=400))
    u = (xs .- o_x) ./ S
    ys = yaxis .- A .* 4 .* u .* (1 .- u)
    lines!(ax, xs, Y.(ys); color=C_DARK, linewidth=5.3)

    # 不动点 0 与 k 处的切线
    lines!(ax, [141, 368], Y.([548, 152]); color=C_RED, linewidth=6.5)
    lines!(ax, [700, 927], Y.([152, 548]); color=C_RED, linewidth=6.5)

    # 数轴上的流向箭头：0 两侧汇入，k 两侧汇入
    open_arrow!(ax, [168, Y(yaxis)], [60, Y(yaxis)])
    open_arrow!(ax, [300, Y(yaxis)], [408, Y(yaxis)])
    open_arrow!(ax, [635, Y(yaxis)], [743, Y(yaxis)])
    open_arrow!(ax, [1007, Y(yaxis)], [899, Y(yaxis)])

    # 不动点：0 空心（不稳定），k 实心（稳定）
    scatter!(ax, [Point2f(o_x, Y(yaxis))]; color=:white, strokecolor=C_DARK,
        strokewidth=3.0, markersize=24)
    scatter!(ax, [Point2f(k_x, Y(yaxis))]; color=C_DARK, markersize=30)

    # 标注
    text!(ax, 166, Y(122); text="X' = f(X)", align=(:left, :bottom),
        fontsize=37, color=C_DARK)
    text!(ax, 254, Y(412.5); text="0", align=(:center, :center),
        fontsize=29, color=C_DARK)
    text!(ax, 822.5, Y(411.5); text="k", align=(:center, :center),
        fontsize=29, color=C_DARK)
    text!(ax, 1092.5, Y(380.5); text="X", align=(:center, :center),
        fontsize=36, color=C_DARK)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_logistic_fixed_plot()
    return fig, Dynamics.save(fig, "bif-fixed-logistic")
end

main()
