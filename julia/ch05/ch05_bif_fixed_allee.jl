# Allee 效应 f(X) = r X (1 - X/K)(X/a - 1) 的不动点：0、a（不稳定）、K（稳定）
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_fixed_allee.jl
# 输出：images/bif-fixed-allee.png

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

function create_allee_fixed_plot()
    W, H = 1334, 576
    fig, ax = schematic_axis(W, H)
    Y(y) = H - y
    C_DARK, C_RED, C_GREEN = "#231f20", "#ec1c24", "#00a551"
    o_x, a_x, k_x = 105.0, 385.0, 1035.0
    yax = 346.0
    ylow = 527.0

    # 上轴、竖轴与下方流向轴
    lines!(ax, [94, 1241], [Y(yax), Y(yax)]; color=C_DARK, linewidth=1.3)
    lines!(ax, [o_x, o_x], [Y(82), Y(yax)]; color=C_DARK, linewidth=1.3)
    lines!(ax, [o_x, 1241], [Y(ylow), Y(ylow)]; color=C_DARK, linewidth=1.3)

    # 过 0、a、k 的三次曲线（像素坐标拟合原图）
    xs = collect(range(o_x, 1092.0; length=500))
    ys = yax .+ 4.46e-6 .* (xs .- o_x) .* (xs .- a_x) .* (xs .- k_x)
    lines!(ax, xs, Y.(ys); color=C_DARK, linewidth=5.3)

    # 三个零点处的切线
    lines!(ax, [25, 186], Y.([247, 441]); color=C_RED, linewidth=6.5)
    lines!(ax, [260, 513], Y.([436, 252]); color=C_RED, linewidth=6.5)
    lines!(ax, [979, 1093], Y.([196, 486]); color=C_RED, linewidth=6.5)

    # 虚线投影（手动画短段，避免 linestyle 向量在 CairoMakie 下丢弃后续图元）
    dash = Point2f[]
    for x in (o_x, a_x, k_x), y0 in 360.0:13.0:509.0
        push!(dash, Point2f(x, Y(y0)),
            Point2f(x, Y(min(y0 + 7.0, 516.0))))
    end
    linesegments!(ax, dash; color=C_DARK, linewidth=1.4)

    # 上、下两行的不动点：0 与 k 实心，a 空心
    for (x, y) in ((o_x, yax), (k_x, yax), (o_x, ylow), (k_x, ylow))
        scatter!(ax, [Point2f(x, Y(y))]; color=C_DARK, markersize=30)
    end
    for y in (yax, ylow)
        scatter!(ax, [Point2f(a_x, Y(y))]; color=:white,
            strokecolor=C_DARK, strokewidth=3.0, markersize=24)
    end

    # 下方数轴上的流向箭头：0 左侧向左、0 与 a 之间向左、a 与 k 之间向右、k 右侧向左
    open_arrow!(ax, [323, Y(ylow)], [170, Y(ylow)])
    open_arrow!(ax, [673, Y(ylow)], [825, Y(ylow)])
    open_arrow!(ax, [1201, Y(ylow)], [1093, Y(ylow)])

    # 标注
    text!(ax, 76.5, Y(104.5); text="X'", align=(:center, :center),
        fontsize=36, color=C_DARK)
    text!(ax, 88, Y(377.5); text="0", align=(:center, :center),
        fontsize=29, color=C_DARK)
    text!(ax, 401, Y(380.5); text="a", align=(:center, :center),
        fontsize=29, color=C_DARK)
    text!(ax, 1013, Y(376.5); text="k", align=(:center, :center),
        fontsize=29, color=C_DARK)
    text!(ax, 1262.5, Y(341.5); text="X", align=(:center, :center),
        fontsize=36, color=C_DARK)
    text!(ax, 1262.5, Y(523.5); text="X", align=(:center, :center),
        fontsize=36, color=C_DARK)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_allee_fixed_plot()
    return fig, Dynamics.save(fig, "bif-fixed-allee")
end

main()
