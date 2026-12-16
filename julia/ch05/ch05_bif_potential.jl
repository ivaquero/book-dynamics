# 势能 V(x, c) = x⁴/4 - x² - c x 随控制参数 c 的曲线与局部极小点
# 转写自 pop.ipynb「Potential Well」
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_potential.jl
# 输出：images/bif-potential.png

using CairoMakie
using Dynamics

V(x, c) = x^4 / 4 - x^2 - c * x

function stationary_points(c)
    # dV/dx = x³ - 2x - c = 0；极小值满足 d²V/dx² = 3x² - 2 > 0
    roots = cubic_real_roots(1.0, 0.0, -2.0, -c)
    return sort([r for r in roots if 3r^2 - 2 > 0])
end

function create_potential_plot()
    x = collect(range(-3.0, 3.0; length=1200))
    styles = Dict(
        1.0 => ("#d62728", "+1"),
        0.5 => ("#1f3dbf", "+0.5"),
        0.0 => ("#1a7f2e", "0"),
        -0.5 => ("#111111", "-0.5"),
        -1.0 => ("#a020f0", "-1"),
    )
    dot_side = Dict(1.0 => :right, 0.5 => :left, 0.0 => :left,
        -0.5 => :left, -1.0 => :left)

    fig = Figure(size=(600, 400); backgroundcolor=:white)
    ax = Axis(fig[1, 1]; xlabel="X", ylabel="Potential Energy",
        limits=(-3.05, 3.05, -4.6, 15.2),
        xgridvisible=false, ygridvisible=false,
        topspinevisible=true, rightspinevisible=true)

    # 按原图图例的列优先顺序绘制：左列 +1/+0.5/0，右列 -0.5/-1
    for c in [1.0, -0.5, 0.5, -1.0, 0.0]
        color, lab = styles[c]
        lines!(ax, x, V.(x, c); color, linewidth=2, label=lab)
        mins = stationary_points(c)
        if !isempty(mins)
            xp = dot_side[c] == :right ? maximum(mins) : minimum(mins)
            scatter!(ax, [xp], [V(xp, c)]; color, markersize=7)
        end
    end

    # 两支箭头：指向 c = +1 的右极小与左侧势阱方向
    arrows2d!(ax, [Point2f(-1.45, -2.15), Point2f(0.70, -1.05)],
        [Point2f(0.40, 2.20), Point2f(0.65, -1.00)];
        color=:black, shaftwidth=1.6, tiplength=12, tipwidth=8)
    axislegend(ax, "Control Parameter: c"; position=:ct, nbanks=2,
        framevisible=false, labelsize=9, titlefontsize=9)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_potential_plot()
    return fig, Dynamics.save(fig, "bif-potential")
end

main()
