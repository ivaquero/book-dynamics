# Logistic 映射吸引子带与 Lyapunov 指数 λ(μ) 对照（μ ∈ [3, 4]）
# 复现 images/logistic-lyapunov.png 原图版式：标题 + 红散点 + 黑色实线 λ=0 + 蓝曲线 + 右下 legend
# 运行（仓库根目录）：julia --project julia/ch10_ind_lyapunov.jl
# 输出：images/logistic-lyapunov.svg（散点多，PNG+base64 壳，同 gaussian-map）
# 注：更早版本 μs 误扫到 23（步距 20/n 而非 1/n），λ 曲线与横轴错位，本版本数据已修正

using CairoMakie
using Dynamics
using Base64
using Printf

function main()
    book_theme!()
    μs = range(3.0, 4.0; length = 1601)

    xs_all = Float64[]      # 吸引子采样点的 (μ, x)
    attr_all = Float64[]
    λs = Float64[]
    for μ in μs
        x = 0.1
        for _ in 1:500      # 舍瞬态
            x = logistic_map(x, μ)
        end
        acc = 0.0
        for k in 1:400
            x = logistic_map(x, μ)
            acc += log(abs(μ - 2 * μ * x))
            if mod(k, 5) == 1
                push!(xs_all, Float64(μ))
                push!(attr_all, x)
            end
        end
        push!(λs, acc / 400)
    end

    fig = Figure(size = (760, 540))
    ax = Axis(fig[1, 1];
              title = "Logistic map versus Lyapunov exponent",
              xlabel = "μ",
              limits = ((3.0, 4.0), (-1.0, 1.0)),
              xticks = collect(range(3.0, 4.0; step = 0.2)),
              yticks = collect(range(-1.0, 1.0; step = 0.25)),
              xticklabelsize = 15, yticklabelsize = 15,
              titlesize = 17, xlabelsize = 17,
              xgridvisible = false, ygridvisible = false)
    # 原图刻度格式：x 一位小数、y 两位小数
    ax.xtickformat = xs -> [@sprintf("%.1f", v) for v in xs]
    ax.ytickformat = ys -> [@sprintf("%.2f", v) for v in ys]

    # 吸引子带（红细点，同原图）
    scatter!(ax, xs_all, attr_all; color = :red, markersize = 2,
            label = "Logistic map")
    # λ=0：黑色实线（原图样式）
    lines!(ax, [3.0, 4.0], [0.0, 0.0]; color = :black, linewidth = 1.2)
    # Lyapunov 指数曲线（蓝）
    lines!(ax, collect(μs), λs; color = :blue, linewidth = 1.4,
           label = "Lyapunov exponent")

    axislegend(ax; position = :rb, framevisible = false, labelsize = 15)

    png_path = joinpath(tempdir(), "dynam_lyap_$(getpid()).png")
    CairoMakie.save(png_path, fig; px_per_unit = 2)
    b64 = base64encode(read(png_path))
    rm(png_path; force = true)
    w, h = 760 * 2, 540 * 2
    svg = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="$w" height="$h" viewBox="0 0 $w $h">
<image width="$w" height="$h" href="data:image/png;base64,$b64"/>
</svg>
"""
    path = Dynamics.figure_path("logistic-lyapunov"; fmt = "svg")
    open(path, "w") do io
        write(io, svg)
    end
    return fig, path
end

main()
