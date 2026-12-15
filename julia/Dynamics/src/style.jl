# 成书绘图样式
# 约定：图一律写到 images/<name>.<ext>，默认光栅格式（PNG）。
# CairoMakie 无窗口显示，脚本 main() 一律以 save 落盘代替 plt.show()。

using Base64

const IMAGE_DIR = normpath(joinpath(@__DIR__, "..", "..", "..", "images"))

# ── 统一字体 ─────────────────────────────────────────────────────
# CJK 字体候选按优先级排列：命中第一个即用于 regular/bold/italic。
# 找不到时返回 nothing，此时保留 CairoMakie 默认字体（DejaVu Sans），
# notebook 侧据 book_zh_enabled() 退回英文标签，避免构建期缺字报错。
const CJK_FONT_CANDIDATES = (
    ("simsun.ttc", "SimSun"),
    ("notoserifsc", "Noto Serif SC"),
    ("notoserifcjk", "Noto Serif CJK SC"),
    ("notosanssc", "Noto Sans SC"),
    ("notosanscjk", "Noto Sans CJK SC"),
    ("sourcehanserif", "Source Han Serif SC"),
    ("sourcehansans", "Source Han Sans SC"),
    ("wqy-zenhei", "WenQuanYi Zen Hei"),
    ("wqy-microhei", "WenQuanYi Micro Hei"),
    ("msyh", "Microsoft YaHei"),
    ("songti", "Songti SC"),
    ("pingfang", "PingFang SC"),
)

function find_cjk_font(paths=Makie.FreeTypeAbstraction.fontpaths())
    for (key, family) in CJK_FONT_CANDIDATES, d in paths
        isdir(d) || continue
        any(f -> occursin(key, lowercase(f)), readdir(d)) && return family
    end
    return nothing
end

"""系统可用的中文字体族名（无则 `nothing`），供 notebook 侧做中/英文标签切换。"""
book_cjk_font() = find_cjk_font()

"""当前环境是否检测到中文字体。"""
book_zh_enabled() = book_cjk_font() !== nothing

"""套用本书统一样式（字体、细网格、隐藏上右框线），创建图之前调用。"""
function book_theme!()
    set_theme!(
        Axis=(
            xgridvisible=true, ygridvisible=true,
            gridwidth=0.5, gridalpha=0.3,
            xminorticksvisible=false, yminorticksvisible=false,
            xlabelsize=10, ylabelsize=10, titlesize=10.5,
            xticklabelsize=9, yticklabelsize=9,
            rightspinevisible=false, topspinevisible=false,
            spinewidth=0.8,
        ),
    )
    cjk = book_cjk_font()
    if cjk !== nothing
        set_theme!(fonts=(regular=cjk, bold=cjk, italic=cjk, bold_italic=cjk))
    end
    return nothing
end

"""返回 `images/<name>.<fmt>` 绝对路径。"""
function figure_path(name; fmt="png")
    mkpath(IMAGE_DIR)
    return joinpath(IMAGE_DIR, "$name.$fmt")
end

"""保存图片到 `images/`，返回路径。"""
function save(fig, name; fmt="png")
    path = figure_path(name; fmt)
    CairoMakie.save(path, fig)
    return path
end

"""
    save_png!(fig, name; px=2) -> path

直接把图渲染为 PNG 写入 `images/<name>.png` 并返回路径。
用于需要像素级保真的图（如元胞自动机的大规模格点）；不再套 SVG/base64 容器。

`px` 为渲染倍率。输出名写成字面量即可，
`julia/verify_figures.jl` 会从脚本源码识别本调用并核对图文溯源。
"""
function save_png!(fig, name::AbstractString; px::Integer=2)
    path = figure_path(name; fmt="png")
    CairoMakie.save(path, fig; px_per_unit=px)
    return path
end

"""画带箭头的坐标轴段：`from` 到 `to`，`head` 为箭头长度（数据坐标）。"""
function axis_arrow!(ax, from, to; color=:black, lw=1.2, head=0.09)
    lines!(ax, [from[1], to[1]], [from[2], to[2]]; color, linewidth=lw)
    dx, dy = to[1] - from[1], to[2] - from[2]
    L = hypot(dx, dy)
    L == 0 && return ax  # 零长度不产生 NaN 方向的箭头
    ux, uy = dx / L, dy / L
    ca, sa = cosd(22), sind(22)
    for s in (+1, -1)
        wx = to[1] - head * (ux * ca - s * uy * sa)
        wy = to[2] - head * (uy * ca + s * ux * sa)
        lines!(ax, [to[1], wx], [to[2], wy]; color, linewidth=lw)
    end
    return ax
end
