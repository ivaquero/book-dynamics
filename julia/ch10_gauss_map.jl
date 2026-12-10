# Gauss 映射分岔图：x_{n+1} = exp(-α·x_n²) + β，β ∈ [-1, 1]，α = 10
# 运行（仓库根目录）：julia --project julia/ch10_gauss_map.jl
# 输出：images/gaussian-map.svg
#
# 正文（第 10 章 Gauss 映射一节）：G(x) = e^(-αx²) + β。分岔图上可见
# 倍周期级联、周期气泡与混沌带——旧参考图即该图，α 取 10 时结构吻合
# （β≈-0.83 首次倍增、中段气泡窗口、右端单支）。
# 逐点 scatter 存 SVG 会产生数十万个 <circle>，故沿用 mandelbrot 脚本的
# PNG + base64 内嵌外壳。

using CairoMakie
using Dynamics
using Base64

const ALPHA = 10.0
const B_LO, B_HI = -1.0, 1.0
const N_B = 1200      # β 采样数
const N_DISCARD = 400 # 每个 β 丢弃的瞬态迭代
const N_KEEP = 300    # 每个 β 记录的轨道点

function main()
    g(x, beta) = exp(-ALPHA * x * x) + beta

    xs = Float64[]; ys = Float64[]
    sizehint!(xs, N_B * N_KEEP); sizehint!(ys, N_B * N_KEEP)
    for beta in range(B_LO, B_HI; length=N_B)
        x = 0.3
        for _ in 1:N_DISCARD
            x = g(x, beta)
            abs(x) > 50 && break   # 发散防护（该参数域实际有界）
        end
        for _ in 1:N_KEEP
            x = g(x, beta)
            push!(xs, beta); push!(ys, x)
        end
    end

    fig = Figure(size=(1000, 700))
    ax = Axis(fig[1, 1]; xlabel=rich("β"), ylabel="x",
        limits=(B_LO, B_HI, -0.5, 1.5))
    scatter!(ax, xs, ys; markersize=1.1, color=RGBf(0.86, 0.08, 0.14))

    png_path = joinpath(tempdir(), "dynam_gauss_$(getpid()).png")
    CairoMakie.save(png_path, fig; px_per_unit=1)
    b64 = base64encode(read(png_path))
    rm(png_path; force=true)
    w, h = 1000, 700
    svg = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="$w" height="$h" viewBox="0 0 $w $h">
<image width="$w" height="$h" href="data:image/png;base64,$b64"/>
</svg>
"""
    path = Dynamics.figure_path("gaussian-map"; fmt="svg")
    open(path, "w") do io
        write(io, svg)
    end
    return fig, path
end

main()
