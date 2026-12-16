### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 15
#> section = 1
#> order = 15
#> title = "第 15 章 非线性系统"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ 67ce0305-7eff-5bfc-885e-410f4349f335
md"""
# 第 15 章 非线性系统

对应 Typst 源文件：`15-非线性系统.typ`。

代码来源：`julia/ch15/ch15_*.jl`（共 1 个脚本）。
"""

# ╔═╡ 8d230312-286a-518e-ac65-f4464e5965c2
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 322f717c-add9-5030-875e-825df78d934f
begin
    using CairoMakie
    using Dynamics
    using Printf
    using Random
    using LinearAlgebra
    using Base64
    using Statistics
    using Agents
    using CellularAutomata
    using DifferentialEquations
    const DE = DifferentialEquations
end

# ╔═╡ 5a4abda8-5bea-5389-bd5e-18c7d7dbcf26
begin
    # 课程脚本原本把图写到 images/；在 notebook 中改为临时目录，避免污染成书插图。
    const _FIGURE_TMP = mktempdir()
    function Dynamics.figure_path(name; fmt="png")
        return joinpath(_FIGURE_TMP, "$(name).$(fmt)")
    end
    _show_result(result) = result isa Tuple && !isempty(result) ? first(result) : result
    # 统一绘图主题（字体、网格、框线），后续所有图继承此设置。
    book_theme!()
    _FIGURE_TMP_READY = true
end

# ╔═╡ d839ebcf-85f6-5644-90d4-a8d766c51754
md"""
### `ch15_linearization.jl`
"""

# ╔═╡ c1e563ea-380d-58a1-84e0-a8d10e296dc3
let
    _FIGURE_TMP_READY
    # 非线性系统相图
    # 系统：ẋ = y，ẏ = x - x³ + y（第 15 章例：临界点 (-1,0)/(0,0)/(1,0)，
    # 外侧双 unstable spiral、原点鞍点；线性化结论见正文）。
    # 原图为 MATLAB 风格：淡紫灰 #EAEAF2 底、密集红色轨线、左右贴边蓝色虚线
    # 长轨线、稀疏淡蓝小箭头底纹、框外黑色刻度 -3..3、粗体 x/y 轴标。
    # 数百条轨线存纯矢量 SVG 过大，沿用 gaussian-map 的 PNG + base64 外壳。
    # 运行（仓库根目录）：julia --project julia/ch15/ch15_linearization.jl
    # 输出：images/linearization.png


    LIM = 3.5
    DT = 0.01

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
        arrows2d!(ax, [Point2f(x, y) for x in g, y in g], qs;
            color=RGBf(0.66, 0.66, 0.96), shaftcolor=RGBf(0.66, 0.66, 0.96),
            shaftwidth=0.3, tipwidth=1.65, tiplength=1.65)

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

        # 直接落盘 PNG（渲染倍率 2，像素尺寸 1120×940）
        path = Dynamics.save_png!(fig, "linearization"; px=2)
        println("图已保存：", path)
        return fig, path
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ 67ce0305-7eff-5bfc-885e-410f4349f335
# ╔═╡ 8d230312-286a-518e-ac65-f4464e5965c2
# ╔═╡ 322f717c-add9-5030-875e-825df78d934f
# ╔═╡ 5a4abda8-5bea-5389-bd5e-18c7d7dbcf26
# ╔═╡ d839ebcf-85f6-5644-90d4-a8d766c51754
# ╔═╡ c1e563ea-380d-58a1-84e0-a8d10e296dc3
