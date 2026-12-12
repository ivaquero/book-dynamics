# 成书绘图样式
# 约定：图一律写到 images/<name>.<ext>，默认矢量格式。
# CairoMakie 无窗口显示，脚本 main() 一律以 save 落盘代替 plt.show()。

using Base64

const IMAGE_DIR = normpath(joinpath(@__DIR__, "..", "..", "..", "images"))

"""套用本书统一样式（serif 风格、细网格、隐藏上右框线），创建图之前调用。"""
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
    return nothing
end

"""返回 `images/<name>.<fmt>` 绝对路径。`chapter` 保留以兼容既有调用。"""
function figure_path(name; chapter=nothing, fmt="svg")
    mkpath(IMAGE_DIR)
    return joinpath(IMAGE_DIR, "$name.$fmt")
end

"""保存图片到 `images/`，返回路径。"""
function save(fig, name; chapter=nothing, fmt="svg")
    path = figure_path(name; chapter, fmt)
    CairoMakie.save(path, fig)
    return path
end

"""
    embed_png_as_svg!(fig, name; w, h, px=2) -> path

把光栅渲染的图以 base64 data URI 嵌入 SVG，写入 `images/<name>.svg` 并返回路径。
用于需要像素级保真、不便直接矢量输出的图（如元胞自动机的大规模格点）。

`w` / `h` 为 SVG viewBox 尺寸（像素），`px` 为渲染倍率。输出名写成字面量即可，
`julia/verify_figures.jl` 会从脚本源码识别本调用并核对图文溯源。
"""
function embed_png_as_svg!(fig, name::AbstractString; w::Integer, h::Integer, px::Integer=2)
    png_path = joinpath(tempdir(), "dynam_$(name)_$(getpid()).png")
    CairoMakie.save(png_path, fig; px_per_unit=px)
    b64 = base64encode(read(png_path))
    rm(png_path; force=true)
    svg = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="$w" height="$h" viewBox="0 0 $w $h">
<image width="$w" height="$h" href="data:image/png;base64,$b64"/>
</svg>
"""
    path = figure_path(name; fmt="svg")
    write(path, svg)
    return path
end

"""画带箭头的坐标轴段：`from` 到 `to`，`head` 为箭头长度（数据坐标）。"""
function axis_arrow!(ax, from, to; color=:black, lw=1.2, head=0.09)
    lines!(ax, [from[1], to[1]], [from[2], to[2]]; color, linewidth=lw)
    dx, dy = to[1] - from[1], to[2] - from[2]
    L = hypot(dx, dy)
    ux, uy = dx / L, dy / L
    ca, sa = cosd(22), sind(22)
    for s in (+1, -1)
        wx = to[1] - head * (ux * ca - s * uy * sa)
        wy = to[2] - head * (uy * ca + s * ux * sa)
        lines!(ax, [to[1], wx], [to[2], wy]; color, linewidth=lw)
    end
    return ax
end
