# Logistic 方程初值解族六面板图：复现 images/bif-logistic.png（1152×552，透明底）。
# 2×3 六个面板分别取增长率 r = -1.0, -0.5, 0.0, 0.5, 1.0, 1.5，
# 每面板绘出 dx/dt = r x (1 - x) 在初值 x0 = 0, 0.05, …, 1 下的 21 条解析解
# x(t) = 1 / (1 + (1/x0 - 1) e^{-rt})，颜色按 matplotlib hsv 色图等分。
# 坐标轴、刻度、字符格与线宽均按原图逐像素重建。
# 运行（仓库根目录）：julia --project julia/ch05_bif_logistic.jl
# 输出：images/bif-logistic.png

using CairoMakie
using Dynamics

const W, H = 1152, 552
const BLK = RGBf(0, 0, 0)
Y(y) = H - (y + 0.5)   # 像素行 y（原点左上）→ Makie 纵坐标
Xc(x) = x + 0.5        # 像素列 x → Makie 横坐标（像素中心约定）

const _FONT_DIR = let
    cands = (normpath(joinpath(@__DIR__, "..", "fonts")),
        normpath(joinpath(pwd(), "fonts")))
    idx = findfirst(isdir, cands)
    idx === nothing ? "" : cands[idx]
end
# 像素级复刻例外：字形沿 advance 宽度定位，字体文件即布局参数，不继承统一主题字体。
# 4 个原字体已合并为单一 book-unified.ttf（重叠字符保留 STIX 字形），度量表见下方。
const F_BOOK = joinpath(_FONT_DIR, "book-unified.ttf")

# ---------- 布局常量（像素，原点左上） ----------
const XL = (87.74, 440.40, 793.05)   # 左脊 x 中心（三列）
const Y0 = (232.10, 489.80)          # 底脊 / 数据 y = 0 的像素行（两行）
const SX = 25.95                     # px / t
const SY = 160.40                    # px / x
const XR_END = 266.1                 # 底脊右端相对 xl 的偏移
const XL_END = -6.66                 # 底脊左端外伸（t = 0 刻度）
const YT_END = 4.4                   # 左脊下端外伸（x = 0 刻度）
const YT_TOP = -164.65               # 左脊上端相对 y0 的偏移
const SPINE_A = 0.71                 # 轴线 / 刻度不透明度（原图实测覆盖率 0.71 px）
const SPINE_LW = 1.0
const SPINE_COL = RGBAf(0, 0, 0, SPINE_A)
const TICK_LEN = 2.4
const LINE_W = 1.42                  # 解曲线线宽（px）
const ROWS_R = (-1.0, -0.5, 0.0, 0.5, 1.0, 1.5)

# ---------- 颜色：matplotlib hsv 色图 21 等分 ----------
function hsv2rgb(h)
    h = mod(h, 1.0) * 6
    i = floor(Int, h)
    f = h - i
    p, q, t = 0.0, 1 - f, f
    return (
        i == 0 ? (1.0, t, p) : i == 1 ? (q, 1.0, p) : i == 2 ? (p, 1.0, t) :
                                                      i == 3 ? (p, q, 1.0) : i == 4 ? (t, p, 1.0) : (1.0, p, q)
    )
end
line_color(k) = (c=hsv2rgb(k / 20); RGBf(c...))

# ---------- 字形度量（em 比例；来自 book-unified.ttf） ----------
# 正体字形（源自 STIXGeneral）：adv, lsb, ink width
const MREG = Dict(
    '0' => (0.500, 0.024, 0.452), '1' => (0.500, 0.111, 0.283),
    '5' => (0.500, 0.031, 0.407), '.' => (0.250, 0.070, 0.111),
    '(' => (0.333, 0.048, 0.256), ')' => (0.333, 0.029, 0.256),
    '=' => (0.685, 0.048, 0.589), '\u2212' => (0.685, 0.064, 0.557),
)
# 斜体字形（源自 STIXGeneralItalic）：adv, lsb, ink width
const MITA = Dict(
    'x' => (0.444, -0.027, 0.474), 'r' => (0.389, 0.045, 0.367),
    't' => (0.278, 0.038, 0.258),
)
# book-unified.ttf 刻度数字：adv, lsb, ink width, ybot, ytop（由 book-unified.ttf 实测）
const MDV = Dict(
    '0' => (0.500, 0.024, 0.452, -0.014, 0.676),
    '1' => (0.500, 0.111, 0.283, 0.0, 0.676),
    '2' => (0.500, 0.029, 0.445, 0.0, 0.676),
    '4' => (0.500, 0.012, 0.461, 0.0, 0.676),
    '6' => (0.500, 0.034, 0.434, -0.014, 0.684),
    '8' => (0.500, 0.056, 0.389, -0.014, 0.676),
    '.' => (0.250, 0.070, 0.111, -0.011, 0.100),
)

# ---------- 排版参数 ----------
const EM_M = 28.9                # 数学字形 em（px）
const EM_D = 28.1                # 刻度数字 em（px）
const CELL_D = 17.25             # 刻度数字字符格宽（px）
const G_R_EQ = 0.246             # r → '=' 间距（em，手调以匹配原图 mathtext 间距）
const G_EQ_MINUS = 0.164         # '=' → '−' 间距
const A_MINUS_D = 0.628          # '−' 前进量
const G_EQ_D = 0.422             # '=' → 数字 间距（无负号时）
const XT_PEN = (0.0, 0.444, 0.731, 1.051)   # x ( t ) 笔位
const TITLE_BASE = -176.38       # 标题基线相对 y0
const XT_BASE = -179.45          # x(t) 基线相对 y0
const TLAB_BASE = 9.65           # 轴末 t 基线相对 y0
const TLAB_PENX = 278.2          # 轴末 t 笔位相对 xl
const XLAB_BASE = 21.05          # x 刻度标签基线相对 y0
const TITLE_DX = 129.8           # r = … 墨迹中心相对 xl

function glyph!(ax, px, baseline, ch, font; em, color=BLK)
    text!(ax, Xc(px), Y(baseline); text=string(ch), font=font, fontsize=em,
        align=(:left, :baseline), color=color)
    return nothing
end

# 标题 "r = v"（数学排版，返回 (ch, 笔位, 是否斜体)）
function layout_title(v)
    str = string(abs(v))
    neg = v < 0
    out = Tuple{Char,Float64,Bool}[]
    pen = 0.0
    push!(out, ('r', pen, true))
    pen += MITA['r'][1] + G_R_EQ
    push!(out, ('=', pen, false))
    if neg
        pen += MREG['='][1] + G_EQ_MINUS
        push!(out, ('\u2212', pen, false))
        pen += A_MINUS_D
    else
        pen += MREG['='][1] + G_EQ_D
    end
    push!(out, (str[1], pen, false))
    pen += MREG[str[1]][1]
    push!(out, ('.', pen, false))
    pen += MREG['.'][1]
    push!(out, (str[3], pen, false))
    return out
end

function create_logistic_plot()
    fig = Figure(size=(W, H); backgroundcolor=:transparent, figure_padding=0)
    ax = Axis(fig[1, 1]; backgroundcolor=:transparent, limits=(0, W, 0, H),
        aspect=DataAspect(),
        xgridvisible=false, ygridvisible=false,
        xticksvisible=false, yticksvisible=false,
        xticklabelsvisible=false, yticklabelsvisible=false,
        leftspinevisible=false, rightspinevisible=false,
        topspinevisible=false, bottomspinevisible=false)
    ax.xminorticksvisible[] = false
    ax.yminorticksvisible[] = false

    for ri in 1:2, ci in 1:3
        xl = XL[ci]
        y0 = Y0[ri]

        # 轴：左脊 + 底脊（在原点处各有外伸短划）
        lines!(ax, [Xc(xl), Xc(xl)], [Y(y0 + YT_TOP), Y(y0 + YT_END)];
            color=SPINE_COL, linewidth=SPINE_LW, linecap=:butt)
        lines!(ax, [Xc(xl + XL_END), Xc(xl + XR_END)], [Y(y0), Y(y0)];
            color=SPINE_COL, linewidth=SPINE_LW, linecap=:butt)

        # 内向刻度
        for tv in (2, 4, 6, 8, 10)
            xt = xl + SX * tv
            lines!(ax, [Xc(xt), Xc(xt)], [Y(y0), Y(y0 - TICK_LEN)];
                color=SPINE_COL, linewidth=SPINE_LW, linecap=:butt)
        end
        for vv in (0.2, 0.4, 0.6, 0.8, 1.0)
            yt = y0 - SY * vv
            lines!(ax, [Xc(xl), Xc(xl + TICK_LEN)], [Y(yt), Y(yt)];
                color=SPINE_COL, linewidth=SPINE_LW, linecap=:butt)
        end

        # 解曲线族
        r = ROWS_R[3*(ri-1)+ci]
        ts = range(0, 10; length=401)
        for k in 0:20
            x0 = k / 20
            xs = [x0 == 0 ? 0.0 : r == 0 ? x0 :
                                  1 / (1 + (1 / x0 - 1) * exp(-r * t)) for t in ts]
            lines!(ax, Xc.(xl .+ SX .* ts), Y.(y0 .- SY .* xs);
                color=line_color(k), linewidth=LINE_W, linecap=:butt)
        end
    end

    # ---------- 文字 ----------
    for ri in 1:2, ci in 1:3
        xl = XL[ci]
        y0 = Y0[ri]
        r = ROWS_R[3*(ri-1)+ci]

        # y 刻度标签（右对齐，字符格中心排布；各字形共用数字基线）
        for (vstr, vv) in (("0.2", 0.2), ("0.4", 0.4), ("0.6", 0.6), ("0.8", 0.8), ("1", 1.0))
            cy = y0 - SY * vv
            base = cy + (MDV['0'][5] + MDV['0'][4]) / 2 * EM_D
            n = length(vstr)
            for (j, ch) in enumerate(vstr)
                cx = (xl - 0.15) - CELL_D / 2 - CELL_D * (n - j)
                adv, lsb, w, ybot, ytop = MDV[ch]
                pen = cx - (lsb + w / 2) * EM_D
                glyph!(ax, pen, base, ch, F_BOOK; em=EM_D)
            end
        end

        # x 刻度标签（以刻度为中心，字符格排布）
        for (tstr, tv) in (("2", 2), ("4", 4), ("6", 6), ("8", 8), ("10", 10))
            tx = xl + SX * tv
            n = length(tstr)
            for (j, ch) in enumerate(tstr)
                cx = tx + (j - (n + 1) / 2) * CELL_D
                adv, lsb, w, ybot, ytop = MDV[ch]
                pen = cx - (lsb + w / 2) * EM_D
                glyph!(ax, pen, y0 + XLAB_BASE, ch, F_BOOK; em=EM_D)
            end
        end

        # 标题 "x(t)"（墨迹中心对齐到 xl - 0.6）
        xt_items = (('x', true), ('(', false), ('t', true), (')', false))
        il, ir = Inf, -Inf
        for (i, (ch, ita)) in enumerate(xt_items)
            m = ita ? MITA[ch] : MREG[ch]
            pen = XT_PEN[i] * EM_M
            il = min(il, pen + m[2] * EM_M)
            ir = max(ir, pen + (m[2] + m[3]) * EM_M)
        end
        sh = (xl - 0.6) - (il + ir) / 2
        for (i, (ch, ita)) in enumerate(xt_items)
            glyph!(ax, sh + XT_PEN[i] * EM_M, y0 + XT_BASE, ch,
                F_BOOK; em=EM_M)
        end

        # 标题 "r = ..."（墨迹中心对齐到 xl + 129.8）
        items = layout_title(r)
        il, ir = Inf, -Inf
        for (ch, p, ita) in items
            m = ita ? MITA[ch] : MREG[ch]
            il = min(il, (p + m[2]) * EM_M)
            ir = max(ir, (p + m[2] + m[3]) * EM_M)
        end
        sh = (xl + TITLE_DX) - (il + ir) / 2
        for (ch, p, ita) in items
            glyph!(ax, sh + p * EM_M, y0 + TITLE_BASE, ch, F_BOOK;
                em=EM_M)
        end

        # 轴末 t
        glyph!(ax, xl + TLAB_PENX, y0 + TLAB_BASE, 't', F_BOOK; em=EM_M)
    end
    return fig
end

function main()
    book_theme!()
    fig = create_logistic_plot()
    return fig, Dynamics.save(fig, "bif-logistic")
end

main()
