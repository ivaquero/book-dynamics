# 坐标按原图像素布置（y 向下，经 Y(y) = H - y 映射到 Makie 坐标）；
# 线宽、箭头轮廓、文字逐字间距均由原图量取。原图文字为 Arial 正体/斜体。
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_pitchfork.jl
# 输出：images/bif-pitchfork.png

using CairoMakie
using Dynamics

W, H = 850, 566
BLK = RGBf(0, 0, 0)
Y(y) = H - y

# 像素级复刻例外：tracked_line! 用 get_extent 读 advance 宽度逐字符定位，
# 字体即布局参数，不继承 book_theme! 的显示字体。
# 优先使用 Arial；缺失时退回 Liberation Sans / DejaVu Sans（系统字体）
function _pf_fonts()
    function find_font(names)
        for d in Makie.FreeTypeAbstraction.fontpaths()
            for f in sort(readdir(d))
                lowercase(f) in names && return joinpath(d, f)
            end
        end
        return nothing
    end
    reg = find_font(("arial.ttf", "liberationsans-regular.ttf"))
    ita = find_font(("ariali.ttf", "liberationsans-italic.ttf"))
    reg === nothing && return ("DejaVu Sans", "DejaVu Sans")
    return (reg, ita === nothing ? reg : ita)
end

# 逐字排版：字距 = 字形 advance + 固定 tracking（原图字距比 Arial 默认宽约 1.5 px）
function tracked_line!(ax, cx, baseline, str, font; fontsize=24.0, tracking=1.5)
    f = Makie.to_font(font)
    adv = [Makie.FreeTypeAbstraction.get_extent(f, c).advance[1] * fontsize for c in str]
    total = sum(adv) + tracking * (length(str) - 1)
    pen = cx - total / 2
    for (i, c) in enumerate(str)
        text!(ax, pen, Y(baseline); text=string(c), font=font, fontsize=fontsize,
            align=(:left, :baseline), color=BLK)
        pen += adv[i] + tracking
    end
    return nothing
end

# 六边形“stealth”箭头头部（平底翼、尖顶、内凹缺口）：
# (cx, tip) 为尖点，L 头长，w 半宽，N 缺口深度，q 翼底平段宽度
function stealth_head(cx, tip, L, w, N, q, up)
    s = up ? 1.0 : -1.0
    return Point2f[
        (cx, Y(tip)),
        (cx + w, Y(tip + s * L)),
        (cx + w - q, Y(tip + s * L)),
        (cx, Y(tip + s * N)),
        (cx - w + q, Y(tip + s * L)),
        (cx - w, Y(tip + s * L)),
    ]
end

# 五次 Bézier 曲线（上下两支对称，控制点按原图拟合）
function bez5(cx, cy, n=500)
    t = range(0, 1; length=n)
    pts = Point2f[]
    for ti in t
        x = 0.0
        y = 0.0
        for (j, c) in enumerate(cx)
            b = binomial(5, j - 1) * (1 - ti)^(5 - (j - 1)) * ti^(j - 1)
            x += b * c
            y += b * cy[j]
        end
        push!(pts, Point2f(x, Y(y)))
    end
    return pts
end

function create_pitchfork_plot()
    fig = Figure(size=(W, H); backgroundcolor=:white, figure_padding=0)
    ax = Axis(fig[1, 1]; backgroundcolor=:white, limits=(0, W, 0, H), aspect=DataAspect(),
        xgridvisible=false, ygridvisible=false,
        xticksvisible=false, yticksvisible=false,
        xticklabelsvisible=false, yticklabelsvisible=false,
        leftspinevisible=false, rightspinevisible=false,
        topspinevisible=false, bottomspinevisible=false)
    ax.xminorticksvisible[] = false
    ax.yminorticksvisible[] = false

    # 横轴与右端箭头
    cy = 530.74
    lines!(ax, [-1.0, 837.0], [Y(cy), Y(cy)]; color=BLK, linewidth=2.98, linecap=:butt)
    tx, ty = 850.51, 530.56
    poly!(ax, Point2f[
        (tx, Y(ty)),
        (tx - 16.20, Y(ty - 7.00)),
        (tx - 16.20 + 0.26, Y(ty - 7.00)),
        (tx - 13.02, Y(ty)),
        (tx - 16.20 + 0.26, Y(ty + 7.00)),
        (tx - 16.20, Y(ty + 7.00)),
    ]; color=BLK, strokewidth=0)

    # a = 0 刻度线
    lines!(ax, [375.81, 375.81], [Y(509.4), Y(530.8)]; color=BLK, linewidth=1.26, linecap=:butt)

    # 叉点下方的竖直点划线箭头（长划 + 短点，周期 12.815 px）
    xd = 375.84
    for k in 0:13
        c = 319.2 + 12.815 * k
        lines!(ax, [xd, xd], [Y(c - 2.17), Y(c + 2.17)]; color=BLK, linewidth=1.75, linecap=:butt)
    end
    for k in -1:13
        cs = 312.6 + 12.815 * k
        lines!(ax, [xd, xd], [Y(cs - 0.55), Y(cs + 0.55)]; color=BLK, linewidth=1.75, linecap=:butt)
    end
    poly!(ax, Point2f[(375.82, Y(503.61)), (375.82 + 5.25, Y(503.61 - 8.03)),
        (375.82 - 5.25, Y(503.61 - 8.03))]; color=BLK, strokewidth=0)

    # 中央水平线：左半实线，右半方点
    cyy = 279.03
    lines!(ax, [17.84, 375.6], [Y(cyy), Y(cyy)]; color=BLK, linewidth=6.93, linecap=:butt)
    for k in 0:26
        cx = 381.34 + 13.419 * k
        lines!(ax, [cx - 3.5, cx + 3.5], [Y(cyy), Y(cyy)]; color=BLK, linewidth=6.93, linecap=:butt)
    end

    # 从叉点向右分出的上下对称两支（五次 Bézier）
    bx = [375.96, 398.54, 431.41, 591.52, 640.85, 754.32]
    by = [279.21, 381.05, 413.15, 479.43, 508.77, 560.00]
    ym = 279.10
    lines!(ax, bez5(bx, by); color=BLK, linewidth=7.1, linecap=:butt, joinstyle=:round)
    lines!(ax, bez5(bx, [2 * ym - v for v in by]); color=BLK, linewidth=7.1, linecap=:butt,
        joinstyle=:round)

    # 六个粗竖箭头（head 参数按原图拟合：cx, tip, tail, up, L, w, N, q, 杆宽）
    arrows = [
        (205.70, 313.55, 404.90, true, 15.85, 11.02, 8.27, 4.76, 3.94),
        (205.78, 251.29, 153.40, false, 15.59, 11.14, 7.40, 4.76, 4.46),
        (527.97, 138.85, 237.45, true, 15.76, 10.97, 7.79, 4.78, 4.41),
        (465.22, 118.48, 41.45, false, 15.14, 11.30, 7.96, 5.37, 4.80),
        (527.94, 419.24, 327.80, false, 15.59, 11.03, 6.97, 5.00, 4.45),
        (456.11, 447.39, 517.00, true, 14.80, 11.73, 7.87, 5.31, 4.83),
    ]
    for (cx, tip, tail, up, L, w, N, q, sw) in arrows
        poly!(ax, stealth_head(cx, tip, L, w, N, q, up); color=BLK, strokewidth=0)
        lines!(ax, [cx, cx], [Y(tip), Y(tail)]; color=BLK, linewidth=sw, linecap=:butt)
    end

    # 文字（右上方合作分支一组、右下方自私分支一组，底部三个参数标签）
    reg, ita = _pf_fonts()
    tracked_line!(ax, 720.9, 102.25, "“Good”", reg)
    tracked_line!(ax, 723.8, 126.85, "Collaborative", reg)
    tracked_line!(ax, 725.0, 152.55, "Behavior", reg)
    tracked_line!(ax, 725.4, 178.25, "The Stag", ita)
    tracked_line!(ax, 736.6, 423.2, "“Bad”", reg)
    tracked_line!(ax, 735.6, 448.95, "Selfish", reg)
    tracked_line!(ax, 737.0, 473.75, "Behavior", reg)
    tracked_line!(ax, 738.0, 499.5, "The Rabbit", ita)
    tracked_line!(ax, 102.9, 563.5, "a < 0", reg)
    tracked_line!(ax, 378.9, 563.55, "a = 0", reg)
    tracked_line!(ax, 663.5, 563.5, "a > 0", reg)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_pitchfork_plot()
    return fig, Dynamics.save(fig, "bif-pitchfork")
end

main()
