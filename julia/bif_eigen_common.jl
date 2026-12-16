# 分岔课件线性相图共用绘图工具（像素画布 + 解析曲线，透明背景）。
# 由 ch01_eigen_real_distinct.jl、ch01_eigen_complex.jl 与 ch01_eigen_repeated.jl 引入。

using CairoMakie

const _BE_DARK = "#131413"
const _BE_BLUE = "#4f6892"
const _BE_RED = "#df3224"
const _BE_CORAL = "#ea6336"
const _BE_OCHRE = "#c56f1c"
const _BE_ORANGE = "#e09c25"
const _BE_YELLOW = "#f9bc20"
const _BE_EIG_RED = "#652620"
const _BE_EIG_OLIVE = "#66511f"

# 轴对齐矩形多边形裁剪（Sutherland–Hodgman）
function _be_clip_edge(poly, inside, inter)
    out = Point2f[]
    isempty(poly) && return out
    prev = poly[end]
    pin = inside(prev)
    for cur in poly
        cin = inside(cur)
        if cin
            pin || push!(out, inter(prev, cur))
            push!(out, cur)
        elseif pin
            push!(out, inter(prev, cur))
        end
        prev = cur
        pin = cin
    end
    return out
end

function _be_clip_poly(poly, xmin, xmax, ymin, ymax)
    p = poly
    p = _be_clip_edge(p, q -> q[1] >= xmin, (a, b) -> begin
        t = (xmin - a[1]) / (b[1] - a[1])
        Point2f(xmin, a[2] + t * (b[2] - a[2]))
    end)
    p = _be_clip_edge(p, q -> q[1] <= xmax, (a, b) -> begin
        t = (xmax - a[1]) / (b[1] - a[1])
        Point2f(xmax, a[2] + t * (b[2] - a[2]))
    end)
    p = _be_clip_edge(p, q -> q[2] >= ymin, (a, b) -> begin
        t = (ymin - a[2]) / (b[2] - a[2])
        Point2f(a[1] + t * (b[1] - a[1]), ymin)
    end)
    p = _be_clip_edge(p, q -> q[2] <= ymax, (a, b) -> begin
        t = (ymax - a[2]) / (b[2] - a[2])
        Point2f(a[1] + t * (b[1] - a[1]), ymax)
    end)
    return p
end

# 线段裁剪（Liang–Barsky）：返回 (t0, t1) 或 nothing
function _be_clip_segment(p, q, xmin, xmax, ymin, ymax)
    dx, dy = q[1] - p[1], q[2] - p[2]
    t0, t1 = 0.0, 1.0
    for (pp, qq) in ((-dx, p[1] - xmin), (dx, xmax - p[1]),
            (-dy, p[2] - ymin), (dy, ymax - p[2]))
        if pp == 0
            qq < 0 && return nothing
        else
            r = qq / pp
            if pp < 0
                r > t1 && return nothing
                r > t0 && (t0 = r)
            else
                r < t0 && return nothing
                r < t1 && (t1 = r)
            end
        end
    end
    return (t0, t1)
end

# 透明画布：坐标即原图像素坐标（左上角为原点，Y(y) = H - y）
function _be_canvas(W, H)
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

# 15×15 均匀网格上的向量场箭头（长短随 |V| 线性缩放，固定箭头尺寸，裁剪到面板内）
function _be_quiver!(ax, pn, M, H; Lmax=0.58)
    x0, x1, y0, y1, cx, cy, s = pn
    xmin, xmax = (x0 - cx) / s, (x1 - cx) / s
    ymin, ymax = (cy - y1) / s, (cy - y0) / s
    a, b, c, d = M
    gx = collect(range(-3, 3; length=15))
    maxmag = maximum(hypot(a * x + b * y, c * x + d * y) for x in gx, y in gx)
    k = Lmax / maxmag
    hl0, hw0, sw0 = 0.255, 0.155, 0.032
    verts = Point2f[]
    faces = CairoMakie.GeometryBasics.TriangleFace{Int}[]
    function emit(poly)
        length(poly) < 3 && return
        base = length(verts)
        append!(verts, poly)
        for i in (firstindex(poly) + 1):(lastindex(poly) - 1)
            push!(faces, CairoMakie.GeometryBasics.TriangleFace{Int}(
                base + 1, base + i, base + i + 1))
        end
    end
    for x in gx, y in gx
        u = k * (a * x + b * y)
        v = k * (c * x + d * y)
        L = hypot(u, v)
        L < 1e-9 && continue
        ux, uy = u / L, v / L
        nx, ny = -uy, ux
        tip = Point2f(x + u, y + v)
        hl = min(hl0, 0.9 * L)
        hw = hw0 * clamp(hl / hl0, 0.35, 1.0)
        sw = sw0 * clamp(min(1.0, L / hl0), 0.55, 1.0)
        bx, by = tip[1] - hl * ux, tip[2] - hl * uy
        emit(_be_clip_poly([tip,
            Point2f(bx + hw / 2 * nx, by + hw / 2 * ny),
            Point2f(bx - hw / 2 * nx, by - hw / 2 * ny)], xmin, xmax, ymin, ymax))
        if L > hl
            emit(_be_clip_poly([
                Point2f(x + sw / 2 * nx, y + sw / 2 * ny),
                Point2f(bx + sw / 2 * nx, by + sw / 2 * ny),
                Point2f(bx - sw / 2 * nx, by - sw / 2 * ny),
                Point2f(x - sw / 2 * nx, y - sw / 2 * ny)], xmin, xmax, ymin, ymax))
        end
    end
    pverts = [Point2f(cx + pt[1] * s, H - (cy - pt[2] * s)) for pt in verts]
    mesh!(ax, pverts, faces; color=_BE_BLUE, shading=false)
    return ax
end

# 折线裁剪为若干条框内连续子折线
function _be_clip_polyline(pts, pn, H)
    x0, x1, y0, y1, cx, cy, s = pn
    xmin, xmax = (x0 - cx) / s, (x1 - cx) / s
    ymin, ymax = (cy - y1) / s, (cy - y0) / s
    pieces = Vector{Vector{Point2f}}()
    cur = Point2f[]
    for i in firstindex(pts):(lastindex(pts) - 1)
        p, q = pts[i], pts[i + 1]
        r = _be_clip_segment(p, q, xmin, xmax, ymin, ymax)
        if r === nothing
            isempty(cur) || (push!(pieces, cur); cur = Point2f[])
            continue
        end
        t0, t1 = r
        a = Point2f(p[1] + t0 * (q[1] - p[1]), p[2] + t0 * (q[2] - p[2]))
        b = Point2f(p[1] + t1 * (q[1] - p[1]), p[2] + t1 * (q[2] - p[2]))
        if isempty(cur)
            cur = Point2f[a, b]
        elseif hypot(cur[end][1] - a[1], cur[end][2] - a[2]) < 1e-6
            push!(cur, b)
        else
            push!(pieces, cur)
            cur = Point2f[a, b]
        end
        if t1 < 1 - 1e-9
            push!(pieces, cur)
            cur = Point2f[]
        end
    end
    isempty(cur) || push!(pieces, cur)
    return [Point2f[Point2f(cx + pt[1] * s, H - (cy - pt[2] * s)) for pt in piece]
            for piece in pieces if length(piece) >= 2]
end

function _be_draw_curves!(ax, pn, H, curves; lw=2.6)
    for (pts, color) in curves
        for piece in _be_clip_polyline(pts, pn, H)
            lines!(ax, piece; color=color, linewidth=lw)
        end
    end
    return ax
end

# 坐标轴：实特征值面板画半轴着色的特征方向（负 x、正 y 暗红；正 x、负 y 暗橄榄）；
# 复特征值面板无实特征方向，画普通黑色坐标轴。
function _be_draw_axes!(ax, pn, H; complex=false)
    x0, x1, y0, y1, cx, cy, s = pn
    if complex
        lines!(ax, [x0, x1], [H - cy, H - cy]; color=_BE_DARK, linewidth=1.2)
        lines!(ax, [cx, cx], [H - y0, H - y1]; color=_BE_DARK, linewidth=1.2)
    else
        lines!(ax, [x0, cx], [H - cy, H - cy]; color=_BE_EIG_RED, linewidth=1.4)
        lines!(ax, [cx, x1], [H - cy, H - cy]; color=_BE_EIG_OLIVE, linewidth=1.4)
        lines!(ax, [cx, cx], [H - y0, H - cy]; color=_BE_EIG_RED, linewidth=1.4)
        lines!(ax, [cx, cx], [H - cy, H - y1]; color=_BE_EIG_OLIVE, linewidth=1.4)
    end
    return ax
end

# 重特征值面板坐标轴：a 星形结点所有方向均为特征方向，沿用半轴着色；
# b 退化结点只有 y 轴为特征方向，x 轴用普通深色，y 轴用不稳定特征色暗红。
function _be_draw_repeated_axes!(ax, pn, H, pi)
    if pi == 1
        return _be_draw_axes!(ax, pn, H; complex=false)
    end
    x0, x1, y0, y1, cx, cy, s = pn
    lines!(ax, [x0, x1], [H - cy, H - cy]; color=_BE_DARK, linewidth=1.2)
    lines!(ax, [cx, cx], [H - y0, H - y1]; color=_BE_EIG_RED, linewidth=1.4)
    return ax
end

# 方框、四边朝内主/次刻度、刻度标签、x/y 轴名与面板标签
function _be_draw_frame!(ax, pn, H; tickfs=16.0, labfs=16.5, panelfs=35.0,
        xlabel="x", ylabel="y", panel="a", label_dy=0.0, label_dx=10.0)
    x0, x1, y0, y1, cx, cy, s = pn
    lines!(ax, Point2f[(x0, H - y0), (x1, H - y0), (x1, H - y1),
        (x0, H - y1), (x0, H - y0)]; color=_BE_DARK, linewidth=1.0)
    tseg = Point2f[]
    for v in -3:3
        px = cx + v * s
        for (ey, dir) in ((y1, -1), (y0, 1))
            push!(tseg, Point2f(px, H - ey), Point2f(px, H - (ey + dir * 5)))
        end
        py = cy - v * s
        for (ex, dir) in ((x0, 1), (x1, -1))
            push!(tseg, Point2f(ex, H - py), Point2f(ex + dir * 5, H - py))
        end
    end
    for v in range(-3.2, 3.2; step=0.2)
        isapprox(v, round(v); atol=1e-6) && continue
        px = cx + v * s
        for (ey, dir) in ((y1, -1), (y0, 1))
            push!(tseg, Point2f(px, H - ey), Point2f(px, H - (ey + dir * 2.5)))
        end
        py = cy - v * s
        for (ex, dir) in ((x0, 1), (x1, -1))
            push!(tseg, Point2f(ex, H - py), Point2f(ex + dir * 2.5, H - py))
        end
    end
    linesegments!(ax, tseg; color=_BE_DARK, linewidth=0.9)
    for v in -3:3
        txt = (v < 0 ? "−" : "") * string(abs(v))
        text!(ax, Point2f(cx + v * s, H - (y1 + 7)); text=txt,
            align=(:center, :top), fontsize=tickfs, color=_BE_DARK,
            font="DejaVu Sans")
        text!(ax, Point2f(x0 - 3, H - (cy - v * s + 1.5)); text=txt,
            align=(:right, :center), fontsize=tickfs, color=_BE_DARK,
            font="DejaVu Sans")
    end
    text!(ax, Point2f(x1 + label_dx, H - (cy + 3 + label_dy)); text=xlabel,
        align=(:left, :center), fontsize=labfs, color=_BE_DARK,
        font="DejaVu Sans")
    text!(ax, Point2f(cx, H - (y0 - 6)); text=ylabel,
        align=(:center, :bottom), fontsize=labfs, color=_BE_DARK,
        font="DejaVu Sans")
    text!(ax, Point2f(x0 - 25, H - (y0 - 45)); text=panel,
        align=(:left, :top), fontsize=panelfs, color=_BE_DARK, font=:bold)
    return ax
end

# 实特征值面板的解析轨线：a 不稳定结点 y=±C√|x|；b 稳定结点 y=±C x²；
# c 鞍点 y=±C/√|x|；右侧两支红色，左上橙红，左下赭色。
function _be_real_curves(pi)
    xmin, xmax = -3.32, 3.32
    if pi == 1
        C = 1.148
        xs_pos = collect(range(0, xmax; length=320))
        xs_neg = collect(range(xmin, 0; length=320))
        f = x -> C * sqrt(abs(x))
    elseif pi == 2
        C = 0.225
        xs_pos = collect(range(0, xmax; length=260))
        xs_neg = collect(range(xmin, 0; length=260))
        f = x -> C * x^2
    else
        C = 1.707
        xcut = (C / 3.5)^2
        xs_pos = collect(range(xcut, xmax; length=420))
        xs_neg = collect(range(xmin, -xcut; length=420))
        f = x -> C / sqrt(abs(x))
    end
    return [
        ([Point2f(x, f(x)) for x in xs_pos], _BE_RED),
        ([Point2f(x, -f(x)) for x in xs_pos], _BE_RED),
        ([Point2f(x, f(x)) for x in xs_neg], _BE_CORAL),
        ([Point2f(x, -f(x)) for x in xs_neg], _BE_OCHRE),
    ]
end

# 重特征值面板的解析轨线：a 星形结点为过原点的直线族（坐标轴另由 _be_draw_axes! 着色，
# 这里补两对角线）；b 退化结点 J=[[1,0],[1,1]] 的轨线 y = x(C + ln|x|)，x>0 支下凹、
# x<0 支上凸，均以 y 轴为切线方向。
function _be_repeated_curves(pi)
    if pi == 1
        return [
            ([Point2f(-3.6, -3.6), Point2f(3.6, 3.6)], _BE_YELLOW),
            ([Point2f(-3.6, 3.6), Point2f(3.6, -3.6)], _BE_RED),
        ]
    end
    out = Tuple{Vector{Point2f},String}[]
    for (C, col_pos, col_neg) in ((-0.37875, _BE_RED, _BE_YELLOW),
            (-1.2280, _BE_ORANGE, _BE_RED))
        xs_pos = collect(range(0.0, 3.6; length=600))
        xs_neg = collect(range(-3.6, 0.0; length=600))
        f = x -> x == 0 ? 0.0 : x * (C + log(abs(x)))
        push!(out, ([Point2f(x, f(x)) for x in xs_pos], col_pos))
        push!(out, ([Point2f(x, f(x)) for x in xs_neg], col_neg))
    end
    return out
end

# 复特征值面板的对数螺线束：a 不稳定螺点 r = A e^{-θ}；b 稳定螺点 r = A e^{θ}；
# c 中心为 r = 1、2、3 的同心圆（原图配色）。
const _BE_SPIRAL_A = [(1.98, _BE_RED), (6.44, _BE_RED), (14.4, _BE_RED),
    (69.71, _BE_RED), (46.42, _BE_CORAL), (150.22, _BE_OCHRE),
    (2.96, _BE_ORANGE), (332.16, _BE_YELLOW)]
const _BE_SPIRAL_B = [(2.0, _BE_RED), (6.49, _BE_RED), (68.59, _BE_RED),
    (333.6, _BE_RED), (149.25, _BE_CORAL), (45.9, _BE_OCHRE),
    (3.01, _BE_ORANGE), (14.32, _BE_YELLOW)]

function _be_complex_curves(pi)
    out = Tuple{Vector{Point2f},String}[]
    if pi == 1
        for (A, col) in _BE_SPIRAL_A
            th = collect(range(log(A / 4.7), log(A / 0.004); length=900))
            r = A .* exp.(-th)
            push!(out, ([Point2f(r[i] * cos(th[i]), r[i] * sin(th[i]))
                for i in eachindex(th)], col))
        end
    elseif pi == 2
        for (A, col) in _BE_SPIRAL_B
            th = collect(range(log(0.004 / A), log(4.7 / A); length=900))
            r = A .* exp.(th)
            push!(out, ([Point2f(r[i] * cos(th[i]), r[i] * sin(th[i]))
                for i in eachindex(th)], col))
        end
    else
        th = collect(range(0, 2pi; length=600))
        for (rad, col) in ((1.0, _BE_RED), (2.0, _BE_ORANGE), (3.0, _BE_RED))
            push!(out, ([Point2f(rad * cos(t), rad * sin(t)) for t in th], col))
        end
    end
    return out
end

function _be_figure(kind)
    if kind == :real
        W, H = 1194, 419
        panels = [
            (44.0, 373.0, 48.0, 378.0, 208.5, 213.0, 49.5),
            (430.0, 760.0, 48.0, 378.0, 595.0, 213.0, 49.5),
            (826.0, 1156.0, 48.0, 378.0, 991.0, 213.0, 49.5),
        ]
        mats = [(2.0, 0.0, 0.0, 1.0), (-1.0, 0.0, 0.0, -2.0), (2.0, 0.0, 0.0, -1.0)]
        fig, ax = _be_canvas(W, H)
        for (i, pn) in enumerate(panels)
            _be_quiver!(ax, pn, mats[i], H)
            _be_draw_axes!(ax, pn, H; complex=false)
            _be_draw_curves!(ax, pn, H, _be_real_curves(i))
            _be_draw_frame!(ax, pn, H; panel=("a", "b", "c")[i], label_dx=10.0)
        end
        return fig
    elseif kind == :complex
        # 统一版式：内容四边留白 40 px（按 2× 栅格计，即 20 设计单位），
        # 三块边框外沿间距均为 112 px（56 设计单位），面板尺寸 333×334 设计单位不变。
        W, H = 1196, 434
        panels = [
            (45.0, 378.0, 58.0, 392.0, 211.5, 225.0, 49.92),
            (435.0, 768.0, 58.0, 392.0, 601.5, 225.0, 49.92),
            (825.0, 1158.0, 58.0, 392.0, 991.5, 225.0, 49.92),
        ]
        mats = [(1.0, 1.0, -1.0, 1.0), (-1.0, 1.0, -1.0, -1.0), (0.0, 1.0, -1.0, 0.0)]
        fig, ax = _be_canvas(W, H)
        for (i, pn) in enumerate(panels)
            _be_quiver!(ax, pn, mats[i], H)
            _be_draw_axes!(ax, pn, H; complex=true)
            _be_draw_curves!(ax, pn, H, _be_complex_curves(i))
            _be_draw_frame!(ax, pn, H; panel=("a", "b", "c")[i], label_dx=8.5)
        end
        return fig
    elseif kind == :repeated
        W, H = 798, 419
        panels = [
            (44.0, 373.0, 48.0, 378.0, 208.5, 213.0, 49.5),
            (430.0, 760.0, 48.0, 378.0, 595.0, 213.0, 49.5),
        ]
        mats = [(1.0, 0.0, 0.0, 1.0), (1.0, 0.0, 1.0, 1.0)]
        fig, ax = _be_canvas(W, H)
        for (i, pn) in enumerate(panels)
            _be_quiver!(ax, pn, mats[i], H)
            _be_draw_repeated_axes!(ax, pn, H, i)
            _be_draw_curves!(ax, pn, H, _be_repeated_curves(i))
            _be_draw_frame!(ax, pn, H; panel=("a", "b")[i], label_dx=10.0)
        end
        return fig
    else
        error("unknown figure kind: $kind")
    end
end
