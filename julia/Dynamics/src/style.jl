# 成书绘图样式（对应 python/dynamics/plot_style.py）。
# 约定：图一律写到 images/<name>.<ext>，默认矢量格式。
# CairoMakie 无窗口显示，脚本 main() 一律以 save 落盘代替 plt.show()。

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
