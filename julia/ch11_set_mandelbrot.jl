# Mandelbrot 集：生成书稿引用的 images/mandelbrot-set.svg
# 运行（仓库根目录）：julia --project julia/ch11_set_mandelbrot.jl
# 输出：images/mandelbrot-set.svg（覆盖同名参考图，使书稿直接引用生成结果）
#
# 参考图的关键约定：
#   显示域 [-2.5, 1.0] × [-1.5, 1.5]；1000×1000 网格、50 次迭代；
#   逃逸计数以约 [10.25, 48.2] 归一化到 afmhot 色带（深红→橙→黄→白）；
#   白底 1090×545 画布，中央 420×420 方形绘图区，白色网格线与深灰刻度。

using CairoMakie
using Dynamics
using Printf
using Base64

const X_RANGE = (-2.5, 1.0)
const Y_RANGE = (-1.5, 1.5)
const N_POINTS = 1000
const N_ITER = 50
const CMIN, CMAX = 10.25, 48.2
const GRID_COLOR = RGBf(241 / 255, 241 / 255, 241 / 255)
const TEXT_COLOR = RGBf(38 / 255, 38 / 255, 38 / 255)

"""按参考图的无阈值规则计算逃逸计数 Q[j, i]。"""
function escape_counts()
    xs = range(X_RANGE[1], X_RANGE[2]; length=N_POINTS)
    ys = range(Y_RANGE[1], Y_RANGE[2]; length=N_POINTS)
    Q = Matrix{Float64}(undef, N_POINTS, N_POINTS)
    for (j, yi) in enumerate(ys), (i, xr) in enumerate(xs)
        c = complex(xr, yi)
        z = c
        q = 0.0
        for _ in 1:N_ITER
            isfinite(abs(z)) || break
            q += 1
            z = z^2 + c
        end
        Q[j, i] = q
    end
    return xs, ys, Q
end

"""参考图使用的 afmhot 连续色带：`2t`、`2t-1/2`、`2t-1` 三段裁剪。"""
function afmhot_palette(n=256)
    colors = Vector{typeof(RGBf(0, 0, 0))}(undef, n)
    colors[1] = RGBf(10 / 255, 0, 0)  # 参考图最暗处不是纯黑
    for k in 2:n
        t = (k - 1) / (n - 1)
        colors[k] = RGBf(clamp(2t, 0, 1), clamp(2t - 0.5, 0, 1), clamp(2t - 1, 0, 1))
    end
    return colors
end

function main()
    xs, ys, Q = escape_counts()

    fig = Figure(size=(1090, 545), backgroundcolor=:white)
    ax = Axis(
        fig;
        # 参考图绘图区：像素 x=349..768、y=65..484（Makie 的 y 自下而上）
        bbox=BBox(349, 768, 61, 480),
        limits=(X_RANGE[1], X_RANGE[2], Y_RANGE[1], Y_RANGE[2]),
        aspect=nothing,
        backgroundcolor=:white,
        # 网格与边框在 image! 之后手工绘制，确保压在栅格图层之上
        xgridvisible=false, ygridvisible=false,
        bottomspinevisible=false, leftspinevisible=false,
        topspinevisible=false, rightspinevisible=false,
        xticks=range(X_RANGE[1], X_RANGE[2]; length=7),
        yticks=range(Y_RANGE[1], Y_RANGE[2]; length=6),
        xtickformat=vs -> [@sprintf("%.1f", v) for v in vs],
        ytickformat=vs -> [@sprintf("%.1f", v) for v in vs],
        xticklabelsize=20, yticklabelsize=20,
        xticklabelcolor=TEXT_COLOR, yticklabelcolor=TEXT_COLOR,
        xticklabelfont="Times New Roman", yticklabelfont="Times New Roman",
        xticksize=0, yticksize=0,
        xtickalign=0, ytickalign=0,
        xlabelvisible=false, ylabelvisible=false,
        xminorticksvisible=false, yminorticksvisible=false,
    )

    # Q 的下标是 [y, x]，image! 需要 [x, y]，故转置
    image!(
        ax, (xs[1], xs[end]), (ys[1], ys[end]), (Q' .- CMIN) ./ (CMAX - CMIN);
        colormap=cgrad(afmhot_palette()), colorrange=(0, 1), interpolate=false,
    )

    xlo, xhi = X_RANGE
    ylo, yhi = Y_RANGE
    for xv in range(xlo, xhi; length=7)
        lines!(ax, [xv, xv], [ylo, yhi]; color=GRID_COLOR, linewidth=1.5)
    end
    for yv in range(ylo, yhi; length=6)
        lines!(ax, [xlo, xhi], [yv, yv]; color=GRID_COLOR, linewidth=1.5)
    end

    # 参考图为 1090×545。像素图若直接存 SVG，CairoMakie 会把每个像素画成矩形
    # （数百 MB），故先渲染 PNG、以 base64 内嵌进一层 SVG 外壳——与原参考图的
    # 光栅内嵌结构一致，typst 正常渲染。
    png_path = joinpath(tempdir(), "dynam_mandelbrot_$(getpid()).png")
    CairoMakie.save(png_path, fig; px_per_unit=1)
    b64 = base64encode(read(png_path))
    rm(png_path; force = true)
    w, h = 1090, 545
    svg = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="$w" height="$h" viewBox="0 0 $w $h">
<image width="$w" height="$h" href="data:image/png;base64,$b64"/>
</svg>
"""
    path = Dynamics.figure_path("mandelbrot-set"; fmt="svg")
    open(path, "w") do io
        write(io, svg)
    end
    return fig, path
end

main()
