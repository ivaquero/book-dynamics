# 鞍结分岔的三个相线子图
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_saddle_node.jl
# 输出：images/bif-saddle-node.png

using CairoMakie
using Dynamics

W, H = 615, 488
BLUE = RGBf(96/255, 135/255, 176/255)
RED = RGBf(204/255, 30/255, 0.0)
CURVE_RED = RGBf(178/255, 20/255, 0.0)
PURPLE = RGBf(0.42, 0.17, 0.58)
WHITE = RGBf(1, 1, 1)
Y(y) = H - (y + 0.5)
Xc(x) = x + 0.5

FD = let
    cands = (normpath(joinpath(@__DIR__, "..", "..", "fonts")),
        normpath(joinpath(pwd(), "fonts")))
    idx = findfirst(isdir, cands)
    idx === nothing ? "" : cands[idx]
end
# 像素级复刻例外：字形沿 advance 宽度定位，字体文件即布局参数，不继承统一主题字体。
# 4 个原字体已合并为单一 book-unified.ttf（重叠字符保留 STIX 字形），度量表见下方。
F_BOOK = joinpath(FD, "book-unified.ttf")

# adv, lsb, ink width, ybot, ytop (em)
MREG = Dict(
    '0' => (0.500, 0.024, 0.452, -0.014, 0.676),
    '2' => (0.500, 0.029, 0.445, 0.0, 0.676),
    '=' => (0.685, 0.048, 0.589, 0.120, 0.386),
    '<' => (0.685, 0.056, 0.565, -0.024, 0.534),
    '>' => (0.685, 0.056, 0.565, -0.024, 0.534),
    '+' => (0.685, 0.048, 0.588, -0.041, 0.547),
)
MITA = Dict(
    'x' => (0.444, -0.027, 0.474, -0.011, 0.441),
    'r' => (0.389, 0.045, 0.367, 0.0, 0.441),
)

function gcenter!(ax, cx, cy, ch, font; em, color=RGBf(0, 0, 0))
    m = haskey(MITA, ch) ? MITA[ch] : MREG[ch]
    pen = cx - (m[2] + m[3] / 2) * em
    base = cy + (m[5] + m[4]) / 2 * em
    text!(ax, Xc(pen), Y(base); text=string(ch), font, fontsize=em,
        align=(:left, :baseline), color)
    return nothing
end

function gbaseline!(ax, pen, base, ch, font; em, color=RGBf(0, 0, 0))
    text!(ax, Xc(pen), Y(base); text=string(ch), font, fontsize=em,
        align=(:left, :baseline), color)
    return nothing
end

function dot!(ax, cx, cy; r=2.0, color=RGBf(0, 0, 0))
    scatter!(ax, [Xc(cx)], [Y(cy)]; marker=:circle, markersize=2r,
        color, strokewidth=0)
end

function arrow!(ax, tip, base, cy; half=6.0)
    poly!(ax, Point2f[(Xc(tip), Y(cy)), (Xc(base), Y(cy - half)),
        (Xc(base), Y(cy + half))]; color=BLUE, strokewidth=0)
end

function curve_branch!(ax, cx, cy, coef, dmax; n=220, lw=3.0)
    ds = range(0.0, dmax; length=n)
    pts = Point2f[]
    for d in ds
        x = cx + coef[1] * sqrt(d) + coef[2] * d + coef[3] * d^1.5 + coef[4] * d^2
        push!(pts, (Xc(x), Y(cy - d)))
    end
    lines!(ax, pts; color=CURVE_RED, linewidth=lw, linecap=:butt)
end

function circle_outline!(ax, cx, cy, r; color=RED, lw=2.0, n=80)
    ts = range(0, 2π; length=n + 1)
    lines!(ax, [Xc(cx + r * cos(t)) for t in ts], [Y(cy + r * sin(t)) for t in ts];
        color, linewidth=lw)
end

function split_dot!(ax, cx, cy, r)
    # 红/白各半的合并平衡点：先红圆盘，再覆盖右半白，最后描红边
    scatter!(ax, [Xc(cx)], [Y(cy)]; marker=:circle, markersize=2r,
        color=RED, strokewidth=0)
    scatter!(ax, [Xc(cx)], [Y(cy)]; marker=:circle, markersize=2(r - 0.9),
        color=WHITE, strokewidth=0)
    rin = r - 0.9
    for dy in (-rin):0.45:rin
        hw = sqrt(max(0.0, rin^2 - dy^2))
        lines!(ax, [Xc(cx - hw), Xc(cx)], [Y(cy + dy), Y(cy + dy)];
            color=RED, linewidth=1.1)
    end
    circle_outline!(ax, cx, cy, r; lw=2.0)
end

function rounded_box!(ax, x0, x1, y0, y1, rad; color=PURPLE, lw=3.0)
    pts = Point2f[]
    corners = ((x1 - rad, y0 + rad, -π/2, 0.0),
        (x1 - rad, y1 - rad, 0.0, π/2),
        (x0 + rad, y1 - rad, π/2, π),
        (x0 + rad, y0 + rad, π, 3π/2))
    for (cx, cy, a0, a1) in corners
        for t in range(a0, a1; length=15)
            push!(pts, (Xc(cx + rad * cos(t)), Y(cy + rad * sin(t))))
        end
    end
    push!(pts, pts[1])
    lines!(ax, pts; color, linewidth=lw)
end

function tracked_line!(ax, pen, baseline, str, font; em, tracking=0.0, color=PURPLE)
    f = Makie.to_font(font)
    for ch in str
        adv = Makie.FreeTypeAbstraction.get_extent(f, ch).advance[1] * em
        text!(ax, Xc(pen), Y(baseline); text=string(ch), font, fontsize=em,
            align=(:left, :baseline), color)
        pen += adv + tracking
    end
    return nothing
end

function create_plot()
    fig = Figure(size=(W, H); backgroundcolor=:transparent, figure_padding=0)
    ax = Axis(fig[1, 1]; backgroundcolor=:transparent, limits=(0, W, 0, H),
        aspect=DataAspect(), xgridvisible=false, ygridvisible=false,
        xticksvisible=false, yticksvisible=false,
        xticklabelsvisible=false, yticklabelsvisible=false,
        leftspinevisible=false, rightspinevisible=false,
        topspinevisible=false, bottomspinevisible=false)
    ax.xminorticksvisible[] = false
    ax.yminorticksvisible[] = false

    # 坐标轴（两条横轴各带左右箭头；r<0 的横轴另有中间向左箭头）
    for (x0, x1, cy) in ((7.0, 197.0, 184.7), (342.0, 539.0, 256.6), (144.0, 341.0, 464.6))
        lines!(ax, [Xc(x0), Xc(x1)], [Y(cy), Y(cy)]; color=BLUE, linewidth=2.0)
        arrow!(ax, x0, x0 + 17.0, cy; half=6.5)
        arrow!(ax, x1, x1 - 17.0, cy; half=6.5)
    end
    for (cx, y0, y1) in ((98.7, 73.0, 277.0), (440.2, 107.0, 311.0), (242.4, 293.0, 495.0))
        lines!(ax, [Xc(cx), Xc(cx)], [Y(y0), Y(y1)]; color=BLUE, linewidth=2.0)
    end
    arrow!(ax, 89.0, 106.0, 184.7; half=6.5)

    # 三条曲线：x = cx + b1√d + b2 d + b3 d^{3/2} + b4 d²，d = cy - y
    curve_branch!(ax, 102.0, 218.5, (-5.291191, -0.177158, 0.012386, -0.000720), 150.0)
    curve_branch!(ax, 102.0, 218.5, (4.081394, 0.335389, -0.023597, 0.000938), 150.0)
    curve_branch!(ax, 440.5, 256.5, (-5.273960, -0.270134, 0.031553, -0.001661), 145.0)
    curve_branch!(ax, 440.5, 256.5, (7.852088, -0.423335, 0.034821, -0.000638), 145.0)
    curve_branch!(ax, 244.0, 449.5, (-4.632010, -0.311794, 0.022909, -0.001015), 149.0)
    curve_branch!(ax, 244.0, 449.5, (4.658421, 0.267840, -0.021305, 0.000948), 149.0)

    # 不动点：r<0 时稳定实心 + 不稳定空心；r=0 时两半合并
    scatter!(ax, [Xc(66.5)], [Y(184.5)]; marker=:circle, markersize=13.0,
        color=RED, strokewidth=0)
    scatter!(ax, [Xc(133.0)], [Y(184.5)]; marker=:circle, markersize=15.0,
        color=WHITE, strokecolor=RED, strokewidth=2.0)
    split_dot!(ax, 440.0, 256.5, 9.0)

    # 数学符号（STIX）
    for (cx, cy, dx, dy) in ((77.5, 94.5, 82.5, 76.0),
        (420.5, 166.5, 423.0, 148.0),
        (222.5, 342.5, 225.5, 324.5))
        gcenter!(ax, cx, cy, 'x', F_BOOK; em=46.0)
        dot!(ax, dx, dy; r=2.2)
    end
    for (cx, cy) in ((189.0, 212.5), (535.0, 286.5), (332.5, 435.0))
        gcenter!(ax, cx, cy, 'x', F_BOOK; em=46.0)
    end
    # r < 0
    gcenter!(ax, 9.0, 32.0, 'r', F_BOOK; em=40.0)
    gcenter!(ax, 39.0, 32.0, '<', F_BOOK; em=32.0)
    gcenter!(ax, 70.5, 27.0, '0', F_BOOK; em=41.0)
    # r = 0
    gcenter!(ax, 531.5, 180.5, 'r', F_BOOK; em=43.0)
    lines!(ax, [Xc(553.0), Xc(573.0)], [Y(176.5), Y(176.5)]; color=RGBf(0, 0, 0), linewidth=2.6)
    lines!(ax, [Xc(553.0), Xc(573.0)], [Y(181.5), Y(181.5)]; color=RGBf(0, 0, 0), linewidth=2.6)
    gcenter!(ax, 594.0, 174.5, '0', F_BOOK; em=43.0)
    # r > 0
    gcenter!(ax, 382.5, 438.5, 'r', F_BOOK; em=43.0)
    gcenter!(ax, 414.0, 438.5, '>', F_BOOK; em=34.0)
    gcenter!(ax, 445.0, 433.0, '0', F_BOOK; em=43.0)
    # 公式框内 ẋ = r + x²
    gcenter!(ax, 449.5, 45.0, 'x', F_BOOK; em=42.0)
    dot!(ax, 448.5, 27.5; r=2.7)
    lines!(ax, [Xc(470.0), Xc(489.0)], [Y(42.5), Y(42.5)]; color=RGBf(0, 0, 0), linewidth=2.4)
    lines!(ax, [Xc(470.0), Xc(489.0)], [Y(47.5), Y(47.5)]; color=RGBf(0, 0, 0), linewidth=2.4)
    gcenter!(ax, 510.5, 45.5, 'r', F_BOOK; em=42.0)
    gcenter!(ax, 539.0, 45.0, '+', F_BOOK; em=34.0)
    gcenter!(ax, 571.5, 45.0, 'x', F_BOOK; em=42.0)
    gcenter!(ax, 590.0, 28.0, '2', F_BOOK; em=29.0)

    # 标题、下划线、公式框
    text!(ax, Xc(111.0), Y(37.0); text="Saddle-Node bifurcation", font=F_BOOK,
        fontsize=21.0, align=(:left, :baseline), color=PURPLE)
    lines!(ax, [Xc(112.0), Xc(365.5)], [Y(40.3), Y(40.3)]; color=PURPLE,
        linewidth=2.6)
    rounded_box!(ax, 428.5, 612.0, 1.5, 75.5, 13.0; lw=4.0)
    return fig
end

function main()
    book_theme!()
    fig = create_plot()
    return fig, Dynamics.save(fig, "bif-saddle-node")
end

main()
