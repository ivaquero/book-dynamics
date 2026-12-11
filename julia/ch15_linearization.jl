# 非线性系统相图
# 系统：ẋ = y，ẏ = x - x³ + y（第 15 章例：临界点 (-1,0)/(0,0)/(1,0)，
# 外侧双 unstable spiral、原点鞍点；线性化结论见正文）。
# 原图为 MATLAB 风格：淡紫灰 #EAEAF2 底、密集红色轨线、左右贴边蓝色虚线
# 长轨线、稀疏淡蓝小箭头底纹、框外黑色刻度 -3..3、粗体 x/y 轴标。
# 数百条轨线存纯矢量 SVG 过大，沿用 gaussian-map 的 PNG + base64 外壳。
# 运行（仓库根目录）：julia --project julia/ch15_linearization.jl
# 输出：images/linearization.svg

using CairoMakie
using Dynamics
using Base64

const LIM = 3.5
const DT = 0.01

f(x, y) = (y, x - x^3 + y)

# 定步长 RK4；轨线越出方框即终止
function integrate(x0, y0, tmax)
    px = Float64[x0]
    py = Float64[y0]
    x, y = float(x0), float(y0)
    n = Int(tmax / DT)
    for _ in 1:n
        k1x, k1y = f(x, y)
        k2x, k2y = f(x + DT / 2 * k1x, y + DT / 2 * k1y)
        k3x, k3y = f(x + DT / 2 * k2x, y + DT / 2 * k2y)
        k4x, k4y = f(x + DT * k3x, y + DT * k3y)
        x += DT / 6 * (k1x + 2k2x + 2k3x + k4x)
        y += DT / 6 * (k1y + 2k2y + 2k3y + k4y)
        if abs(x) > LIM + 0.05 || abs(y) > LIM + 0.05
            break
        end
        push!(px, x)
        push!(py, y)
    end
    return px, py
end

function main()
    fig = Figure(size=(560, 470))
    ax = Axis(fig[1, 1];
        limits=(-LIM, LIM, -LIM, LIM), aspect=DataAspect(),
        xticks=-3:3, yticks=-3:3,
        xlabel="x", ylabel="y",
        xlabelsize=19, ylabelsize=19,
        xticklabelsize=16, yticklabelsize=16,
        backgroundcolor=RGBf(0.918, 0.918, 0.949),  # #EAEAF2
        xgridvisible=false, ygridvisible=false,
        xticksize=7, yticksize=7,
        xtickalign=-1, ytickalign=-1,
        leftspinevisible=false, rightspinevisible=false,
        topspinevisible=false, bottomspinevisible=false)

    # 淡蓝小箭头底纹（原图 quiver 残留效果；0.15 的 Arrows2D 无 normalization，手工归一）
    g = range(-3.3, 3.3; length=15)
    qs = [
        let (u, v) = f(x, y)
            n = max(hypot(u, v), 1e-9)
            Point2f(0.09u / n, 0.09v / n)
        end for x in g, y in g
    ]
    arrows!(ax, [Point2f(x, y) for x in g, y in g], qs;
        color=RGBf(0.66, 0.66, 0.96), linewidth=0.6,
        arrowsize=2.2, linecolor=RGBf(0.66, 0.66, 0.96))

    # 红色轨线族：四边 + 内部网格布种子，前向积分 T = 28（原图红线密集充满方框）
    red = RGBf(1.0, 0.0, 0.0)
    seeds = vcat(
        [[(s, y0) for y0 in range(-LIM, LIM; length=56)] for s in (-LIM + 0.05, LIM - 0.05)]...,
        [[(x0, s) for x0 in range(-LIM, LIM; length=56)] for s in (-LIM + 0.05, LIM - 0.05)]...,
        [[(x0, y0) for y0 in range(-3.2, 3.2; length=13), x0 in range(-3.2, 3.2; length=13)]...],
    )
    for (x0, y0) in seeds
        px, py = integrate(x0, y0, 28.0)
        length(px) > 4 && lines!(ax, px, py; color=red, linewidth=1.15)
    end

    # 蓝色虚线：左右贴边长轨线（原图 x = ±3.5 附近的蛇形蓝虚线）
    for y0 in range(-3.2, 3.2; length=5)
        px, py = integrate(LIM - 0.06, y0, 60.0)
        lines!(ax, px, py; color=RGBf(0, 0, 1), linewidth=1.1, linestyle=:dash)
        px, py = integrate(-LIM + 0.06, y0, 60.0)
        lines!(ax, px, py; color=RGBf(0, 0, 1), linewidth=1.1, linestyle=:dash)
    end

    png_path = joinpath(tempdir(), "dynam_lin_$(getpid()).png")
    CairoMakie.save(png_path, fig; px_per_unit=2)
    b64 = base64encode(read(png_path))
    rm(png_path; force=true)
    w, h = 560 * 2, 470 * 2
    svg = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="$w" height="$h" viewBox="0 0 $w $h">
<image width="$w" height="$h" href="data:image/png;base64,$b64"/>
</svg>
"""
    path = Dynamics.figure_path("linearization"; fmt="svg")
    open(path, "w") do io
        write(io, svg)
    end
    println("图已保存：", path)
    return fig, path
end

main()
