### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 5
#> section = 1
#> order = 5
#> title = "第 5 章 分岔理论"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ f62a4e65-f62a-5f5f-a81a-0e5495730716
md"""
# 第 5 章 分岔理论

对应 Typst 源文件：`05-分岔理论.typ`。

代码来源：`julia/ch05_*.jl`（共 13 个脚本）。
"""

# ╔═╡ 02775b6d-cf19-5816-81c8-03fb57b8500e
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 509a0b37-32f7-5718-a1fd-9da646f4a12d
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

# ╔═╡ 70dbc694-64cf-5289-88e1-7c372fe0941a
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

    # 字体统一由 Dynamics.book_theme!() 管理；中/英文标签开关取自包级探测结果。
    const _ZH = book_zh_enabled()

    # 本组复现图写回仓库 images/（与其它单元写临时目录不同）。
    const _IMAGES_DIR = let
        candidates = (normpath(joinpath(pwd(), "images")),
            normpath(joinpath(pwd(), "..", "..", "images")),
            normpath(joinpath(pwd(), "..", "images")))
        idx = findfirst(isdir, candidates)
        idx === nothing ? mktempdir() : candidates[idx]
    end
    function _save_png(fig, name)
        path = joinpath(_IMAGES_DIR, name)
        CairoMakie.save(path, fig)
        return path
    end
end

# ╔═╡ 5de2a2e4-12da-5e7e-b867-ee269dbf559d
md"""
### `ch05_bif_hopf.jl`
"""

# ╔═╡ 1e8cbeb9-66bd-5aff-b587-599a1686c8f4
let
    _FIGURE_TMP_READY
    # Hopf 分岔示意图双面板：左（超临界）r=0 先实后虚 + 实线 sqrt 分支；
    # 右 r=0 先虚后实 + 虚线 sqrt 分支
    # 复现 images/bif-hopf.png 原图（黑白线稿，箭头轴）
    # 运行（仓库根目录）：julia --project julia/ch05_bif_hopf.jl
    # 输出：images/bif-hopf.png


    function draw_panel!(fig, col; neg_style, pos_style, branch_ls)
        ax = Axis(fig[1, col]; limits=((-0.78, 1.32), (-0.62, 1.45)))
        hidedecorations!(ax)
        ax.leftspinevisible = ax.rightspinevisible = ax.topspinevisible = ax.bottomspinevisible = false

        axis_arrow!(ax, (-0.6, -0.34), (-0.6, 1.34); head=0.06)
        axis_arrow!(ax, (-0.6, -0.34), (1.24, -0.34))
        text!(ax, Point2f(-0.52, 1.26); text="r", fontsize=17)
        text!(ax, Point2f(1.2, -0.4); text="μ", fontsize=17,
            align=(:center, :top))

        # 零刻度
        lines!(ax, [-0.6, -0.55], [0.0, 0.0]; color=:black, linewidth=1.1)
        text!(ax, Point2f(-0.63, 0.0); text="0", fontsize=15, align=(:right, :center))
        lines!(ax, [0.0, 0.0], [-0.34, -0.29]; color=:black, linewidth=1.1)
        text!(ax, Point2f(0.0, -0.4); text="0", fontsize=15, align=(:center, :top))

        # 平凡分支 r = 0：负侧与正侧实虚互换
        lines!(ax, [-0.55, 0.0], [0.0, 0.0]; color=:black, linewidth=1.5,
            linestyle=neg_style)
        lines!(ax, [0.0, 1.18], [0.0, 0.0]; color=:black, linewidth=1.5,
            linestyle=pos_style)

        # 周期分支 r = √μ（μ > 0，线型随面板）
        mu = range(0.015, 1.15; length=150)
        lines!(ax, mu, sqrt.(mu); color=:black, linewidth=1.5, linestyle=branch_ls)

        return ax
    end

    function main()
        book_theme!()
        fig = Figure(size=(820, 350))

        # 左面板：r=0 左实右虚，sqrt 分支实线（超临界）
        draw_panel!(fig, 1; neg_style=:solid, pos_style=:dash, branch_ls=:solid)
        # 右面板：r=0 左虚右实，sqrt 分支虚线（复刻原图笔样）
        draw_panel!(fig, 2; neg_style=:dash, pos_style=:solid, branch_ls=:dash)

        return fig, Dynamics.save(fig, "bif-hopf")
    end

    _show_result(main())
end

# ╔═╡ 45812e86-958a-52db-b166-3037ab52c50f
md"""
### `ch05_bif_logistic.jl`
"""

# ╔═╡ 19e3f347-d2d8-5289-bc98-2eb0e3849b65
let
    _FIGURE_TMP_READY
    # 带捕获 Logistic 模型的实根个数分布（鞍结分岔）
    # 运行（仓库根目录）：julia --project julia/ch05_bif_logistic.jl
    # 输出：images/bif-logistic.png


    function create_bifurcation_plot()
        h_vals = collect(range(0.0, 1.0; length=20))
        a_vals = collect(range(0.0, 1.0; length=20))
        matrix = number_track(h_vals, a_vals)

        fig = Figure(size=(480, 420))
        ax = Axis(fig[1, 1]; xlabel="a", ylabel="h")
        hm = heatmap!(ax, a_vals, h_vals, matrix; colormap=:viridis, colorrange=(0, 3))
        Colorbar(fig[1, 2], hm; label="roots", width=12)

        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_bifurcation_plot()
        return fig, Dynamics.save(fig, "bif-logistic")
    end

    _show_result(main())
end

# ╔═╡ 8022e9bb-40c3-5a97-91c1-7950ede823de
md"""
### `ch05_bif_opinion.jl`
"""

# ╔═╡ 9b129bee-81ca-5d47-815e-96a434df0774
let
    _FIGURE_TMP_READY
    # 舆论模型：a=1.3 时的三个平衡点
    # 运行（仓库根目录）：julia --project julia/ch05_bif_opinion.jl
    # 输出：images/bif-opinion.png


    function create_opinion_plot()
        a = 1.3
        x = collect(range(-1.0, 1.0; length=201))
        values = opinion.(x, a)
        roots = [bisect(opinion, lo, hi, a) for (lo, hi) in ((-1.0, -0.5), (-0.5, 0.5), (0.5, 1.0))]

        fig = Figure(size=(540, 420))
        ax = Axis(fig[1, 1]; xlabel="X", ylabel="dX/dt", limits=(-1, 1, -1, 1))
        lines!(ax, x, values)
        lines!(ax, x, zeros(length(x)); color=:black)
        scatter!(ax, roots, opinion.(roots, a); color=:red, markersize=6)

        println("The null points are $(roots[1]), $(roots[2]), and $(roots[3])")
        return fig, ax, roots
    end

    function main()
        book_theme!()
        fig, _, _ = create_opinion_plot()
        return fig, Dynamics.save(fig, "bif-opinion")
    end

    _show_result(main())
end

# ╔═╡ a3f9a959-d025-59d4-bbcd-b961fd7ce4b9
md"""
### `ch05_bif_pitchfork_logistic.jl`
"""

# ╔═╡ bd978dfa-2976-5641-83ab-1118c4b600fa
let
    _FIGURE_TMP_READY
    # 带捕获 Logistic 模型的平衡点随参数 a 的分支（跨临界分岔）
    # 运行（仓库根目录）：julia --project julia/ch05_bif_pitchfork_logistic.jl
    # 输出：images/bif-pitchfork-logistic.png


    """二分法求根，替代 python scipy.optimize.brentq。"""
    function bifurcation()
        a_vals = collect(range(1.0, 0.1; length=10))
        h_vals = collect(range(1.0, 0.01; length=100))
        x_vals = collect(range(0.01, 1.0; length=100))
        stable_x, stable_y, unstable_x, unstable_y = Float64[], Float64[], Float64[], Float64[]

        for a in a_vals, h in h_vals
            values = logistic.(x_vals, h, a)
            crossings = [x_vals[i+1] for i in 1:(length(values)-1)
                                         if (values[i] <= 0 && values[i+1] >= 0) ||
                (values[i] >= 0 && values[i+1] <= 0)]
            for x in crossings
                root = if sign(logistic(x - 0.02, h, a)) != sign(logistic(x + 0.02, h, a))
                    bisect(logistic, x - 0.02, x + 0.02, h, a)
                else
                    x
                end
                if stability(root, logistic, h, a)
                    push!(stable_x, h)
                    push!(stable_y, root)
                else
                    push!(unstable_x, h)
                    push!(unstable_y, root)
                end
            end
        end
        return stable_x, stable_y, unstable_x, unstable_y
    end

    function create_bifurcation_plot()
        sx, sy, ux, uy = bifurcation()
        fig = Figure(size=(540, 420))
        ax = Axis(fig[1, 1]; xlabel="h", ylabel="X")
        scatter!(ax, sx, sy; color=:green, markersize=3)
        scatter!(ax, ux, uy; color=:red, markersize=3)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_bifurcation_plot()
        return fig, Dynamics.save(fig, "bif-pitchfork-logistic")
    end

    _show_result(main())
end

# ╔═╡ 88bce1e6-af80-5ff4-9b38-2b0f7cee89d4
md"""
### `ch05_bif_pitchfork_opinion.jl`
"""

# ╔═╡ 2bcb7d7c-1908-56a4-bb8d-2b591c6552c3
let
    _FIGURE_TMP_READY
    # 舆论模型的平衡点分支（音叉分岔）
    # 运行（仓库根目录）：julia --project julia/ch05_bif_pitchfork_opinion.jl
    # 输出：images/bif-pitchfork-opinion.png


    function pitchfork(a_vals, x_vals)
        stable_x, stable_y, unstable_x, unstable_y = Float64[], Float64[], Float64[], Float64[]
        for a in a_vals
            values = opinion.(x_vals, a)
            crossings = [x_vals[i+1] for i in 1:(length(values)-1)
                                         if (values[i] <= 0 && values[i+1] >= 0) ||
                (values[i] >= 0 && values[i+1] <= 0)]
            for x in crossings
                root = bisect(opinion, x - 0.02, x + 0.02, a)
                if stability(root, opinion, a)
                    push!(stable_x, a)
                    push!(stable_y, root)
                else
                    push!(unstable_x, a)
                    push!(unstable_y, root)
                end
            end
        end
        return stable_x, stable_y, unstable_x, unstable_y
    end

    function create_pitchfork_plot()
        a_vals = collect(range(-1.0, 2.0; length=301))
        x_vals = collect(range(-1.0, 1.0; length=201))
        sx, sy, ux, uy = pitchfork(a_vals, x_vals)

        fig = Figure(size=(540, 420))
        ax = Axis(fig[1, 1]; xlabel="a", ylabel="X")
        scatter!(ax, sx, sy; color=:green, markersize=3)
        scatter!(ax, ux, uy; color=:red, markersize=3)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_pitchfork_plot()
        return fig, Dynamics.save(fig, "bif-pitchfork-opinion")
    end

    _show_result(main())
end

# ╔═╡ ac517e68-4fee-5fa2-8e01-49562ef80e5e
md"""
### `ch05_bif_saddle.jl`
"""

# ╔═╡ bc89f9f2-a0a4-505e-8133-84426152589a
let
    _FIGURE_TMP_READY
    # 鞍结分岔示意图：x = ±√μ 上实下虚、箭头轴 L 形版式
    # 复现 images/bif-saddle.png 原图（黑白线稿，无外框无网格）
    # 运行（仓库根目录）：julia --project julia/ch05_bif_saddle.jl
    # 输出：images/bif-saddle.png


    function main()
        book_theme!()
        fig = Figure(size=(440, 480))
        ax = Axis(fig[1, 1]; limits=((-0.62, 1.35), (-1.38, 1.28)))
        hidedecorations!(ax)
        ax.leftspinevisible = ax.rightspinevisible = ax.topspinevisible = ax.bottomspinevisible = false

        # 轴：左侧纵轴（x）+ 底部横轴（μ），带箭头
        axis_arrow!(ax, (-0.45, -1.1), (-0.45, 1.16))
        axis_arrow!(ax, (-0.45, -1.1), (1.27, -1.1))
        text!(ax, Point2f(-0.38, 1.08); text="x", fontsize=18)
        text!(ax, Point2f(1.22, -1.17); text="μ", fontsize=18,
            align=(:center, :top))

        # 零刻度短线与标签
        lines!(ax, [-0.45, -0.4], [0.0, 0.0]; color=:black, linewidth=1.1)
        text!(ax, Point2f(-0.48, 0.0); text="0", fontsize=16, align=(:right, :center))
        lines!(ax, [0.0, 0.0], [-1.1, -1.05]; color=:black, linewidth=1.1)
        text!(ax, Point2f(0.0, -1.16); text="0", fontsize=16, align=(:center, :top))

        # 分岔曲线：上支实线、下支虚线
        mu = range(0.02, 1.06; length=160)
        lines!(ax, mu, sqrt.(mu); color=:black, linewidth=1.5)
        lines!(ax, mu, .-sqrt.(mu); color=:black, linewidth=1.5, linestyle=:dash)

        return fig, Dynamics.save(fig, "bif-saddle")
    end

    _show_result(main())
end

# ╔═╡ f080fa40-9fc0-55ce-811f-741b739c4011
md"""
### `ch05_bif_saddle_budworm_3d.jl`
"""

# ╔═╡ 15b624d8-a962-5178-974b-07f3995568e6
let
    _FIGURE_TMP_READY
    # Budworm 模型稳定/不稳定平衡点的三维分布
    # 运行（仓库根目录）：julia --project julia/ch05_bif_saddle_budworm_3d.jl
    # 输出：images/bif-budworm-3d.png


    function create_3d_bifurcation_plot()
        rs = collect(range(0.0, 0.6; length=20))
        ks = collect(range(0.0, 40.0; length=20))
        stable, unstable = track_in_3D(rs, ks)

        fig = Figure(size=(560, 460))
        ax = Axis3(fig[1, 1]; xlabel="k", ylabel="r", zlabel="X")
        scatter!(ax, stable[1], stable[2], stable[3]; color=:green, markersize=4)
        scatter!(ax, unstable[1], unstable[2], unstable[3]; color=:red, markersize=4)

        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_3d_bifurcation_plot()
        return fig, Dynamics.save(fig, "bif-budworm-3d")
    end

    _show_result(main())
end

# ╔═╡ 4b4215dd-c1eb-5076-88c0-47ea450d85cb
md"""
### `ch05_bif_saddle_lac.jl`
"""

# ╔═╡ 04054760-e7a3-522e-b5e2-a5ea107dabff
let
    _FIGURE_TMP_READY
    # Lac 操纵子模型的平衡曲线与流箭头（鞍结分岔）
    # 运行（仓库根目录）：julia --project julia/ch05_bif_saddle_lac.jl
    # 输出：images/bif-lac.png


    function create_lac_plot()
        X = collect(range(0.001, 10.0; length=2000))
        a = 0.006
        r = (1 ./ X) .* (a .+ X .^ 2) ./ (1 .+ X .^ 2)

        stable_x, stable_y, unstable_x, unstable_y = Float64[], Float64[], Float64[], Float64[]
        for (ri, x) in zip(r, X)
            if stability(x, lac, a, ri)
                push!(stable_x, ri)
                push!(stable_y, x)
            else
                push!(unstable_x, ri)
                push!(unstable_y, x)
            end
        end

        fig = Figure(size=(540, 420))
        ax = Axis(fig[1, 1]; xlabel="r", ylabel="X", limits=(0, 1, nothing, nothing))
        scatter!(ax, stable_x, stable_y; color=:green, markersize=3)
        scatter!(ax, unstable_x, unstable_y; color=:red, markersize=3)
        lines!(ax, r, X; color=:black)

        for (rv, xs) in ((0.2, [2, 6]), (0.4, [1, 6]), (0.6, [1, 6]))
            arrows_with_r!(ax, rv, xs, lac, a)
        end

        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_lac_plot()
        return fig, Dynamics.save(fig, "bif-lac")
    end

    _show_result(main())
end

# ╔═╡ 2deae49a-33a9-510c-82b6-a294614ae3da
md"""
### `ch05_bif_snic.jl`
"""

# ╔═╡ e9d5c7b6-c450-553d-9b4f-017c72612878
let
    _FIGURE_TMP_READY
    # SNIC 示意图（θ-γ 平面）：θ=0 红色虚线平凡分支、θ=±θ* 蓝色点线周期分支（中段断开）、
    # 红色实/虚 S 形连接弧
    # 复现 images/bif-snic.png 原图版式
    # 运行（仓库根目录）：julia --project julia/ch05_bif_snic.jl
    # 输出：images/bif-snic.png


    # 三次 Bézier 采样，返回 (xs, ys)
    function bez(p0, p1, p2, p3, n=60)
        ts = range(0, 1; length=n)
        pts = map(ts) do t
            s = 1 - t
            (s^3 * p0[1] + 3s^2 * t * p1[1] + 3s * t^2 * p2[1] + t^3 * p3[1],
                s^3 * p0[2] + 3s^2 * t * p1[2] + 3s * t^2 * p2[2] + t^3 * p3[2])
        end
        return first.(pts), last.(pts)
    end

    function main()
        book_theme!()
        fig = Figure(size=(580, 430))
        ax = Axis(fig[1, 1]; limits=((-4.9, 5.15), (-2.5, 2.75)))
        hidedecorations!(ax)
        ax.leftspinevisible = ax.rightspinevisible = ax.topspinevisible = ax.bottomspinevisible = false

        TS = 1.62   # 周期分支高度 θ*

        # 蓝点线：θ=±θ* 两段（中段 [-1.9, 0.4] 留缺口）
        for sgn in (+1, -1)
            for (a, b) in ((-4.4, -1.9), (0.4, 4.4))
                lines!(ax, [a, b], sgn * [TS, TS]; color=:steelblue,
                    linewidth=2.4, linestyle=:dot)
            end
        end

        # γ 轴黑细线 + 红色虚线叠加（θ=0 平凡分支）
        lines!(ax, [-4.5, 4.5], [0, 0]; color=:gray30, linewidth=1.0)
        lines!(ax, [-4.45, 4.5], [0, 0]; color=:crimson, linewidth=2.4,
            linestyle=:dash)

        # 红色实线弧：上蓝线右端 (0.4, θ*) 向左下弯至折返点 (-1.6, 0)
        x1, y1 = bez((0.4, TS), (0.12, 1.06), (-0.55, 0.86), (-1.25, 0.55))
        x2, y2 = bez((-1.25, 0.55), (-1.52, 0.34), (-1.62, 0.2), (-1.58, 0.02))
        lines!(ax, [x1; x2[2:end]], [y1; y2[2:end]]; color=:crimson, linewidth=2.4)

        # 红色虚线弧：折返点向右下 S 形接至下蓝线右端 (0.4, -θ*)
        x3, y3 = bez((-1.58, -0.02), (-1.55, -0.3), (-1.35, -0.55), (-1.0, -0.78))
        x4, y4 = bez((-1.0, -0.78), (-0.35, -1.15), (0.05, -1.32), (0.4, -TS))
        lines!(ax, [x3; x4[2:end]], [y3; y4[2:end]]; color=:crimson, linewidth=2.4,
            linestyle=:dash)

        # 十字箭头轴
        axis_arrow!(ax, (0, -2.1), (0, 2.42); head=0.16)
        axis_arrow!(ax, (-4.5, 0), (4.62, 0); head=0.16)
        text!(ax, Point2f(-0.32, 2.1); text="θ", fontsize=19,
            align=(:right, :bottom))
        text!(ax, Point2f(4.5, -0.2); text="γ", fontsize=19,
            align=(:center, :top))

        return fig, Dynamics.save(fig, "bif-snic")
    end

    _show_result(main())
end

# ╔═╡ 03cac415-1e44-5f12-bdc8-2204abe4248d
md"""
### `ch05_bif_trans_allee.jl`
"""

# ╔═╡ 5da7cb3f-186f-5d67-b732-9da51129e6d5
let
    _FIGURE_TMP_READY
    # Allee 效应模型的稳定性分支与流箭头（跨临界分岔）
    # 运行（仓库根目录）：julia --project julia/ch05_bif_trans_allee.jl
    # 输出：images/bif-transcritical-allee.png


    function create_allee_plot()
        stable_x, stable_y, unstable_x, unstable_y = Float64[], Float64[], Float64[], Float64[]
        zero_x_stable, zero_y_stable = Float64[], Float64[]
        zero_x_unstable, zero_y_unstable = Float64[], Float64[]

        for a in 1:1999
            for (x, sx, sy, ux, uy) in ((a, stable_x, stable_y, unstable_x, unstable_y),
                (1000.0, stable_x, stable_y, unstable_x, unstable_y))
                if stability(x, allee, Float64(a))
                    push!(sx, a)
                    push!(sy, x)
                else
                    push!(ux, a)
                    push!(uy, x)
                end
            end
            if stability(0.0, allee, Float64(a))
                push!(zero_x_stable, a)
                push!(zero_y_stable, 0.0)
            else
                push!(zero_x_unstable, a)
                push!(zero_y_unstable, 0.0)
            end
        end

        fig = Figure(size=(540, 420))
        ax = Axis(fig[1, 1]; xlabel="a", ylabel="X")
        lines!(ax, stable_x, stable_y; color=:green, label="stable")
        lines!(ax, unstable_x, unstable_y; color=:red, label="unstable")
        lines!(ax, zero_x_stable, zero_y_stable; color=:green, linestyle=:dashdot,
            label="zero stable")
        lines!(ax, zero_x_unstable, zero_y_unstable; color=:red, linestyle=:dashdot,
            label="zero unstable")

        for (av, xs) in ((300, [-50, 100, 500, 1200]), (500, [-50, 100, 500, 1200]),
            (1200, [-50, 250, 1110, 1500]))
            arrows_param!(ax, av, xs, allee)
        end

        axislegend(ax; position=:rt)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_allee_plot()
        return fig, Dynamics.save(fig, "bif-transcritical-allee")
    end

    _show_result(main())
end

# ╔═╡ d035984d-6b0f-5784-a835-0f2198ebd741
md"""
### `ch05_bistability1.jl`
"""

# ╔═╡ e8191ee6-5e7c-50ae-a04c-100cc8d38817
let
    _FIGURE_TMP_READY
    # 双稳态（一）：亚临界 Hopf 规范形 dot(r) = r(μ + r² - r⁴) 的分岔图
    # 运行（仓库根目录）：julia --project julia/ch05_bistability1.jl
    # 输出：images/bistability1.png
    #
    # 非零分支即 μ = r⁴ - r²（s = r² 的两支），鞍结点在 μ_S = -1/4（r ≈ 0.71）；
    # 实线为稳定支，虚线为不稳定支；竖直箭头为 μ 往复扫掠时的跳变（磁滞）。


    function main()
        book_theme!()

        s_lo = range(0.004, 0.5; length=200)    # 不稳定内环（中间虚支）
        s_hi = range(0.5, 1.28; length=200)     # 稳定外环（上实支）
        mu_lo = s_lo .^ 2 .- s_lo
        r_lo = sqrt.(s_lo)
        mu_hi = s_hi .^ 2 .- s_hi
        r_hi = sqrt.(s_hi)

        fig = Figure(size=(520, 380))
        ax = Axis(fig[1, 1];
            xlabel=rich("μ"), ylabel="r",
            limits=(-0.45, 0.45, -0.04, 1.22),
            xticks=([-0.25, 0.0], [rich("μ", subscript("s")), "0"]),
            yticks=[0.0, 0.5, 1.0],
        )
        lines!(ax, [-0.45, 0], [0, 0]; color=:black, linewidth=1.4)               # r=0，μ<0 稳定
        lines!(ax, [0, 0.45], [0, 0]; color=:black, linewidth=1.4, linestyle=:dash) # r=0，μ>0 失稳
        lines!(ax, mu_lo, r_lo; color=:black, linewidth=1.4, linestyle=:dash)     # 不稳定环
        lines!(ax, mu_hi, r_hi; color=:black, linewidth=1.4)                      # 稳定 LALC
        # 磁滞跳变：μ 增过 0 向上跳；μ 减到 μ_S 向下跳
        arrows2d!(ax, [Point2f(0.03, 0.05), Point2f(-0.25, 0.66)],
            [Point2f(0, 0.9), Point2f(0, -0.58)];
            color=:black, shaftwidth=1.4, tiplength=14, tipwidth=9)

        return fig, Dynamics.save(fig, "bistability1")
    end

    _show_result(main())
end

# ╔═╡ a8a2e4fa-babf-5af0-95b7-1c11c9caf8bc
md"""
### `ch05_bistability2.jl`
"""

# ╔═╡ bc8ce184-1bff-528d-bcc8-2d9991510e32
let
    _FIGURE_TMP_READY
    # 双稳态（二）：dot(r) = r(μ - r² + r⁴ - 0.28r⁶) 的 S 形分岔图与磁滞回线
    # 运行（仓库根目录）：julia --project julia/ch05_bistability2.jl
    # 输出：images/bistability2.png
    #
    # 非零分支按 s = r² 参数化：μ(s) = s - s² + 0.28s³。
    # 拐折点 μ'(s)=0 给出 s = 0.714（μ_B ≈ 0.305）与 s = 1.667（μ_A ≈ 0.185）；
    # 原点在 μ = 0 经历超临界 Hopf，环的鞍结分岔在 μ_A、μ_B。


    function main()
        book_theme!()

        mu_of = s -> s - s^2 + 0.28 * s^3
        s_dn = range(0.004, 0.7143; length=220)   # 下支（稳定，实线）
        s_md = range(0.7143, 1.6667; length=160)  # 中支（不稳定，虚线）
        s_up = range(1.6667, 2.46; length=160)    # 上支（稳定，实线）

        fig = Figure(size=(520, 380))
        ax = Axis(fig[1, 1];
            xlabel=rich("μ"), ylabel="r",
            limits=(-0.15, 0.72, -0.04, 1.65),
            xticks=([0.0, 0.1852, 0.3051], ["0", rich("μ", subscript("A")), rich("μ", subscript("B"))]),
            yticks=[0.0, 0.5, 1.0, 1.5],
        )
        lines!(ax, [-0.15, 0], [0, 0]; color=:black, linewidth=1.4)                # r=0，μ<0 稳定
        lines!(ax, [0, 0.72], [0, 0]; color=:black, linewidth=1.4, linestyle=:dash) # r=0，μ>0 失稳
        lines!(ax, mu_of.(s_dn), sqrt.(s_dn); color=:black, linewidth=1.4)
        lines!(ax, mu_of.(s_md), sqrt.(s_md); color=:black, linewidth=1.4, linestyle=:dash)
        lines!(ax, mu_of.(s_up), sqrt.(s_up); color=:black, linewidth=1.4)
        # 磁滞跳变：μ 增到下支端点 μ_B 向上跳；μ 减到上支端点 μ_A 向下跳
        arrows2d!(ax, [Point2f(0.3051, 0.9), Point2f(0.1852, 1.28)],
            [Point2f(0, 0.45), Point2f(0, -0.62)];
            color=:black, shaftwidth=1.4, tiplength=14, tipwidth=9)

        return fig, Dynamics.save(fig, "bistability2")
    end

    _show_result(main())
end

# ╔═╡ 47dbad06-ee73-4693-93ef-b40cdd858eff
md"""
## 补充小节：势阱与 Logistic 映射

转写自 `pop.ipynb`：双阱势能曲线与 Logistic 映射的倍周期分岔、典型参数时间序列。复现 `images/bif-potential.png`、`bif-map-logistic.png`、`bif-logistic-map.png`。
"""

# ╔═╡ 0db4a433-fbba-4101-8cf4-b746d6a931af
md"""
### 势阱
"""

# ╔═╡ 93d59f4e-4736-4dee-aa04-47af15bdc75c
let
    _FIGURE_TMP_READY
    # 势能 V(x, c) = x⁴/4 - x² - c x 随控制参数 c 的曲线与局部极小点
    # 转写自 pop.ipynb「Potential Well」；输出：images/bif-potential.png

    V(x, c) = x^4 / 4 - x^2 - c * x

    function stationary_points(c)
        # dV/dx = x³ - 2x - c = 0；极小值满足 d²V/dx² = 3x² - 2 > 0
        roots = cubic_real_roots(1.0, 0.0, -2.0, -c)
        return sort([r for r in roots if 3r^2 - 2 > 0])
    end

    function create_potential_plot()
        x = collect(range(-3.0, 3.0; length=1200))
        styles = Dict(
            1.0 => ("#d62728", "+1"),
            0.5 => ("#1f3dbf", "+0.5"),
            0.0 => ("#1a7f2e", "0"),
            -0.5 => ("#111111", "-0.5"),
            -1.0 => ("#a020f0", "-1"),
        )
        dot_side = Dict(1.0 => :right, 0.5 => :left, 0.0 => :left,
            -0.5 => :left, -1.0 => :left)

        fig = Figure(size=(600, 400); backgroundcolor=:white)
        ax = Axis(fig[1, 1]; xlabel="X", ylabel="Potential Energy",
            limits=(-3.05, 3.05, -4.6, 15.2),
            xgridvisible=false, ygridvisible=false,
            topspinevisible=true, rightspinevisible=true)

        # 按原图图例的列优先顺序绘制：左列 +1/+0.5/0，右列 -0.5/-1
        for c in [1.0, -0.5, 0.5, -1.0, 0.0]
            color, lab = styles[c]
            lines!(ax, x, V.(x, c); color, linewidth=2, label=lab)
            mins = stationary_points(c)
            if !isempty(mins)
                xp = dot_side[c] == :right ? maximum(mins) : minimum(mins)
                scatter!(ax, [xp], [V(xp, c)]; color, markersize=7)
            end
        end

        # 两支箭头：指向 c = +1 的右极小与左侧势阱方向
        arrows2d!(ax, [Point2f(-1.45, -2.15), Point2f(0.70, -1.05)],
            [Point2f(0.40, 2.20), Point2f(0.65, -1.00)];
            color=:black, shaftwidth=1.6, tiplength=12, tipwidth=8)
        axislegend(ax, "Control Parameter: c"; position=:ct, nbanks=2,
            framevisible=false, labelsize=9, titlefontsize=9)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_potential_plot()
        return fig, _save_png(fig, "bif-potential.png")
    end

    _show_result(main())
end

# ╔═╡ aee99414-7148-43de-b09b-f149b2e786ef
md"""
### Logistic 映射：倍周期分岔图（`pop.ipynb`）
"""

# ╔═╡ 51a42e21-9497-49e2-a672-83de6cb3fd29
let
    _FIGURE_TMP_READY
    # Logistic 映射 x_{n+1} = r x_n (1 - x_n) 在 r ∈ [2, 4] 的吸引子分岔图
    # 转写自 pop.ipynb「Logistic Map」；输出：images/bif-map-logistic.png

    function logistic_series(r, x0=0.2, n=200, burn_in=100)
        x = Vector{Float64}(undef, n)
        x[1] = x0
        for i in 1:(n-1)
            x[i+1] = r * x[i] * (1 - x[i])
        end
        return x[(burn_in+1):end]
    end

    function create_logistic_bifurcation_plot()
        r_vals = collect(range(2.0, 4.0; length=200))
        xs = Float64[]
        rs = Float64[]
        for r in r_vals
            append!(xs, logistic_series(r))
            append!(rs, fill(r, 100))
        end

        fig = Figure(size=(600, 300); backgroundcolor=:white)
        ax = Axis(fig[1, 1]; xlabel="r", ylabel="X[t]",
            xgridvisible=false, ygridvisible=false,
            topspinevisible=true, rightspinevisible=true,
            xticks=2.0:0.25:4.0)
        scatter!(ax, rs, xs; color="#1f3dbf", markersize=1.2)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_logistic_bifurcation_plot()
        return fig, _save_png(fig, "bif-map-logistic.png")
    end

    _show_result(main())
end

# ╔═╡ 7c741f0c-4866-47a5-bad3-5a1e12ea6b04
md"""
### Logistic 映射：典型参数时间序列（`pop.ipynb`）
"""

# ╔═╡ b9222784-42ed-4130-b603-c6ce1e83a78c
let
    _FIGURE_TMP_READY
    # 四个参数 r = 2.0 / 3.1 / 3.5 / 3.9：固定点、2 周期、4 周期、混沌
    # 转写自 pop.ipynb「Logistic Map」；输出：images/bif-logistic-map.png

    function logistic_series(r, x0=0.2, n=200, burn_in=100)
        x = Vector{Float64}(undef, n)
        x[1] = x0
        for i in 1:(n-1)
            x[i+1] = r * x[i] * (1 - x[i])
        end
        return x[(burn_in+1):end]
    end

    function create_logistic_series_plot()
        r_values = [2.0, 3.1, 3.5, 3.9]
        titles = _ZH ?
                 ["r = 2.0: 稳定态", "r = 3.1: 2周期",
            "r = 3.5: 4周期", "r = 3.9: 混沌"] :
                 ["r = 2.0: fixed point", "r = 3.1: period 2",
            "r = 3.5: period 4", "r = 3.9: chaos"]

        fig = Figure(size=(800, 600); backgroundcolor=:white)
        axs = [Axis(fig[(i-1)÷2+1, (i-1)%2+1]; title=titles[i],
            xlabel=_ZH ? "迭代步 n" : "iteration n", ylabel=L"$X_n$",
            topspinevisible=true, rightspinevisible=true,
            xticks=0:20:100, yticks=0.0:0.2:1.0) for i in 1:4]
        linkyaxes!(axs...)

        for (ax, r) in zip(axs, r_values)
            series = logistic_series(r)
            scatterlines!(ax, 0:99, series; color="#1f77b4", linewidth=1.0,
                markersize=3)
        end
        return fig, axs
    end

    function main()
        book_theme!()
        fig, _ = create_logistic_series_plot()
        return fig, _save_png(fig, "bif-logistic-map.png")
    end

    _show_result(main())
end

# ╔═╡ e8fecbfb-28e8-4c30-a153-1f559367d608
md"""
## 补充小节：不动点稳定性与 Allee 效应

复现 `images/bif-fixed-logistic.png`、`bif-fixed-stability.png`、`bif-fixed-allee.png`（透明背景，坐标系按原图比例直接放置示意元素）。
"""

# ╔═╡ fc1e17cb-aa3a-42c4-af51-861a001facd2
md"""
### 逻辑斯蒂增长的不动点与稳定性
"""

# ╔═╡ c8439fc1-dae9-4103-aadf-6ed4abcb7f41
let
    _FIGURE_TMP_READY
    # 逻辑斯蒂增长的不动点：f(X) = 4h u(1-u) 过零点 0（不稳定）与 k（稳定），
    # 各零点处画切线，数轴上用箭头标出流向。复现 images/bif-fixed-logistic.png

    # 与原图等大的示意画布：像素坐标（y 向下）映射为绘图坐标（y 向上）
    function schematic_axis(W, H)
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

    # 开口 V 形箭头的流向线（绿色）
    function open_arrow!(ax, tail, tip; color="#00a551", lw=5.0, headlen=44.0,
        halfwidth=14.5)
        d = tip .- tail
        u = d ./ hypot(d[1], d[2])
        n = (-u[2], u[1])
        base = tip .- headlen .* u
        lines!(ax, [Point2f(tail), Point2f(tip)]; color=color, linewidth=lw,
            linecap=:butt)
        linesegments!(ax,
            Point2f[base .+ halfwidth .* n, tip, tip, base .- halfwidth .* n];
            color=color, linewidth=lw, linecap=:butt)
    end

    function create_logistic_fixed_plot()
        W, H = 1136, 568
        fig, ax = schematic_axis(W, H)
        Y(y) = H - y
        C_DARK, C_RED, C_GREEN = "#231f20", "#ec1c24", "#00a551"
        o_x, k_x = 235.0, 826.0
        S, A = 591.0, 290.0
        yaxis = 380.0

        # 坐标轴
        lines!(ax, [28, 1067], [Y(yaxis), Y(yaxis)]; color=C_DARK, linewidth=1.3)
        lines!(ax, [o_x, o_x], [Y(126), Y(506)]; color=C_DARK, linewidth=1.3)

        # 抛物形曲线 f(X) = 4 A u (1 - u)，u = (X - 0)/k
        xs = collect(range(173.0, 886.0; length=400))
        u = (xs .- o_x) ./ S
        ys = yaxis .- A .* 4 .* u .* (1 .- u)
        lines!(ax, xs, Y.(ys); color=C_DARK, linewidth=5.3)

        # 不动点 0 与 k 处的切线
        lines!(ax, [141, 368], Y.([548, 152]); color=C_RED, linewidth=6.5)
        lines!(ax, [700, 927], Y.([152, 548]); color=C_RED, linewidth=6.5)

        # 数轴上的流向箭头：0 两侧汇入，k 两侧汇入
        open_arrow!(ax, [168, Y(yaxis)], [60, Y(yaxis)])
        open_arrow!(ax, [300, Y(yaxis)], [408, Y(yaxis)])
        open_arrow!(ax, [635, Y(yaxis)], [743, Y(yaxis)])
        open_arrow!(ax, [1007, Y(yaxis)], [899, Y(yaxis)])

        # 不动点：0 空心（不稳定），k 实心（稳定）
        scatter!(ax, [Point2f(o_x, Y(yaxis))]; color=:white, strokecolor=C_DARK,
            strokewidth=3.0, markersize=24)
        scatter!(ax, [Point2f(k_x, Y(yaxis))]; color=C_DARK, markersize=30)

        # 标注
        text!(ax, 166, Y(122); text="X' = f(X)", align=(:left, :bottom),
            fontsize=37, color=C_DARK)
        text!(ax, 254, Y(412.5); text="0", align=(:center, :center),
            fontsize=29, color=C_DARK)
        text!(ax, 822.5, Y(411.5); text="k", align=(:center, :center),
            fontsize=29, color=C_DARK)
        text!(ax, 1092.5, Y(380.5); text="X", align=(:center, :center),
            fontsize=36, color=C_DARK)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_logistic_fixed_plot()
        return fig, _save_png(fig, "bif-fixed-logistic.png")
    end

    _show_result(main())
end

# ╔═╡ a4ec11f4-5ad4-4de4-ab04-0d66dc1252df
md"""
### 稳定与不稳定平衡的势阱示意
"""

# ╔═╡ 9c9c3406-11ed-4025-9067-9c36a929ac5c
let
    _FIGURE_TMP_READY
    # 势能图像类比：山顶（不稳定）小球被推离，谷底（稳定）小球被吸引回来
    # 复现 images/bif-fixed-stability.png

    # 与原图等大的示意画布
    function schematic_axis(W, H)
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

    # 渐细的实心箭头（蓝色）
    function filled_arrow!(ax, tail, tip; color="#00adee", headlen=46.0,
        headwidth=31.0, tailw=4.0, basew=8.0)
        d = tip .- tail
        u = d ./ hypot(d[1], d[2])
        n = (-u[2], u[1])
        base = tip .- headlen .* u
        pts = [tail .+ (tailw / 2) .* n, base .+ (basew / 2) .* n,
            base .+ (headwidth / 2) .* n, tip,
            base .- (headwidth / 2) .* n, base .- (basew / 2) .* n,
            tail .- (tailw / 2) .* n]
        poly!(ax, Point2f.(pts); color=color)
    end

    function create_stability_plot()
        W, H = 912, 272
        fig, ax = schematic_axis(W, H)
        Y(y) = H - y
        C_DARK, C_GREEN = "#231f20", "#00a551"

        # 左侧：山顶（不稳定），小球在顶部，箭头向外指
        hill = [(85, 237), (95, 208), (105, 183), (115, 163), (125, 146),
            (135, 131), (145, 118), (155, 106), (165, 95), (175, 86),
            (185, 78), (195, 72), (205, 66), (215, 62), (225, 60), (235, 59),
            (245, 60), (255, 63), (265, 67), (275, 72), (285, 78), (295, 85),
            (305, 93), (315, 102), (325, 112), (335, 123), (345, 135),
            (355, 149), (365, 164), (375, 181), (385, 201), (395, 228),
            (401, 241)]
        lines!(ax, first.(hill), Y.(last.(hill)); color=C_DARK, linewidth=4.4)
        scatter!(ax, [Point2f(235, Y(40.6))]; color=C_GREEN, markersize=58)
        filled_arrow!(ax, [173, Y(55)], [93, Y(142)])
        filled_arrow!(ax, [296, Y(58)], [382, Y(140)])

        # 右侧：谷底（稳定），小球在底部，箭头向内指
        valley = [(525, 31), (535, 68), (545, 103), (555, 132), (565, 156),
            (575, 176), (585, 193), (595, 208), (605, 220), (615, 229),
            (625, 237), (635, 244), (645, 248), (655, 251), (665, 253),
            (675, 253), (685, 252), (695, 250), (705, 246), (715, 241),
            (725, 234), (735, 226), (745, 216), (755, 204), (765, 190),
            (775, 174), (785, 156), (795, 136), (805, 113), (815, 87),
            (825, 57), (835, 28)]
        scatter!(ax, [Point2f(673.5, Y(232.7))]; color=C_GREEN, markersize=58)
        lines!(ax, first.(valley), Y.(last.(valley)); color=C_DARK,
            linewidth=4.4)
        filled_arrow!(ax, [581, Y(94)], [625, Y(195)])
        filled_arrow!(ax, [772, Y(94)], [730, Y(190)])
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_stability_plot()
        return fig, _save_png(fig, "bif-fixed-stability.png")
    end

    _show_result(main())
end

# ╔═╡ 2c541bd4-ac95-4b83-b4f0-c98e72b47a09
md"""
### Allee 效应的不动点
"""

# ╔═╡ 988e8652-a2f7-4436-a261-5a91bf6d2892
let
    _FIGURE_TMP_READY
    # Allee 效应 f(X) = r X (1 - X/K)(X/a - 1) 的不动点：0、a（不稳定）、K（稳定）
    # 上图零点处画切线，下方数轴用箭头标出流向；复现 images/bif-fixed-allee.png

    # 与原图等大的示意画布
    function schematic_axis(W, H)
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

    # 开口 V 形箭头的流向线（绿色）
    function open_arrow!(ax, tail, tip; color="#00a551", lw=5.0, headlen=44.0,
        halfwidth=14.5)
        d = tip .- tail
        u = d ./ hypot(d[1], d[2])
        n = (-u[2], u[1])
        base = tip .- headlen .* u
        lines!(ax, [Point2f(tail), Point2f(tip)]; color=color, linewidth=lw,
            linecap=:butt)
        linesegments!(ax,
            Point2f[base .+ halfwidth .* n, tip, tip, base .- halfwidth .* n];
            color=color, linewidth=lw, linecap=:butt)
    end

    function create_allee_fixed_plot()
        W, H = 1334, 576
        fig, ax = schematic_axis(W, H)
        Y(y) = H - y
        C_DARK, C_RED, C_GREEN = "#231f20", "#ec1c24", "#00a551"
        o_x, a_x, k_x = 105.0, 385.0, 1035.0
        yax = 346.0
        ylow = 527.0

        # 上轴、竖轴与下方流向轴
        lines!(ax, [94, 1241], [Y(yax), Y(yax)]; color=C_DARK, linewidth=1.3)
        lines!(ax, [o_x, o_x], [Y(82), Y(yax)]; color=C_DARK, linewidth=1.3)
        lines!(ax, [o_x, 1241], [Y(ylow), Y(ylow)]; color=C_DARK, linewidth=1.3)

        # 过 0、a、k 的三次曲线（像素坐标拟合原图）
        xs = collect(range(o_x, 1092.0; length=500))
        ys = yax .+ 4.46e-6 .* (xs .- o_x) .* (xs .- a_x) .* (xs .- k_x)
        lines!(ax, xs, Y.(ys); color=C_DARK, linewidth=5.3)

        # 三个零点处的切线
        lines!(ax, [25, 186], Y.([247, 441]); color=C_RED, linewidth=6.5)
        lines!(ax, [260, 513], Y.([436, 252]); color=C_RED, linewidth=6.5)
        lines!(ax, [979, 1093], Y.([196, 486]); color=C_RED, linewidth=6.5)

        # 虚线投影（手动画短段，避免 linestyle 向量在 CairoMakie 下丢弃后续图元）
        dash = Point2f[]
        for x in (o_x, a_x, k_x), y0 in 360.0:13.0:509.0
            push!(dash, Point2f(x, Y(y0)),
                Point2f(x, Y(min(y0 + 7.0, 516.0))))
        end
        linesegments!(ax, dash; color=C_DARK, linewidth=1.4)

        # 上、下两行的不动点：0 与 k 实心，a 空心
        for (x, y) in ((o_x, yax), (k_x, yax), (o_x, ylow), (k_x, ylow))
            scatter!(ax, [Point2f(x, Y(y))]; color=C_DARK, markersize=30)
        end
        for y in (yax, ylow)
            scatter!(ax, [Point2f(a_x, Y(y))]; color=:white,
                strokecolor=C_DARK, strokewidth=3.0, markersize=24)
        end

        # 下方数轴上的流向箭头：0 左侧向左、0 与 a 之间向左、a 与 k 之间向右、k 右侧向左
        open_arrow!(ax, [323, Y(ylow)], [170, Y(ylow)])
        open_arrow!(ax, [673, Y(ylow)], [825, Y(ylow)])
        open_arrow!(ax, [1201, Y(ylow)], [1093, Y(ylow)])

        # 标注
        text!(ax, 76.5, Y(104.5); text="X'", align=(:center, :center),
            fontsize=36, color=C_DARK)
        text!(ax, 88, Y(377.5); text="0", align=(:center, :center),
            fontsize=29, color=C_DARK)
        text!(ax, 401, Y(380.5); text="a", align=(:center, :center),
            fontsize=29, color=C_DARK)
        text!(ax, 1013, Y(376.5); text="k", align=(:center, :center),
            fontsize=29, color=C_DARK)
        text!(ax, 1262.5, Y(341.5); text="X", align=(:center, :center),
            fontsize=36, color=C_DARK)
        text!(ax, 1262.5, Y(523.5); text="X", align=(:center, :center),
            fontsize=36, color=C_DARK)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_allee_fixed_plot()
        return fig, _save_png(fig, "bif-fixed-allee.png")
    end

    _show_result(main())
end

# ╔═╡ 00ab41a1-c9b9-4b4d-9ba2-6beec6a579fe
md"""
## 补充小节：分岔课件中的叉式分岔示意图

复现 `images/bif-pitchfork.png`（850×566，白底黑白线稿）：横轴为参数 \$a\$，
中央水平线在 \$a < 0\$ 段为实线、\$a > 0\$ 段为点线，\$a = 0\$ 处（叉点）向右分出对称的上下两支曲线——
上半支对应“Good / Collaborative / Behavior / The Stag”（合作），下半支对应“Bad / Selfish / Behavior / The Rabbit”（自私）。
六个粗竖箭头指示各区域流向，叉点下方用点划线小箭头指向横轴上的 \$a = 0\$ 刻度。
原图为 Arial 正体与斜体排版（字距略宽于默认），各元素均按原图像素位置、线宽与箭头轮廓重建。
"""

# ╔═╡ c7732267-e89f-4646-9d12-4810f3ce0c94
md"""
### 合作与自私的叉式分岔
"""

# ╔═╡ 6ba5b8c8-f453-4bc3-b346-1659046a60a1
let
    _FIGURE_TMP_READY
    # 复现 images/bif-pitchfork.png：叉式分岔示意图（850×566，白底）。
    # 坐标按原图像素布置（y 向下，经 Y(y) = H - y 映射到 Makie 坐标）；
    # 线宽、箭头轮廓、文字逐字间距均由原图量取。原图文字为 Arial 正体/斜体。

    W, H = 850, 566
    BLK = RGBf(0, 0, 0)
    Y(y) = H - y

    # 像素级复刻例外：tracked_line! 用 get_extent 读 advance 宽度逐字符定位，
    # 字体即布局参数，不继承 book_theme! 的显示字体。
    # 优先使用 Arial；缺失时退回 Liberation Sans / DejaVu Sans（系统字体）
    function _pf_fonts()
        function find_font(names)
            for d in Makie.FreeTypeAbstraction.fontpaths()
                for f in sort(readdir(d))
                    lowercase(f) in names && return joinpath(d, f)
                end
            end
            return nothing
        end
        reg = find_font(("arial.ttf", "liberationsans-regular.ttf"))
        ita = find_font(("ariali.ttf", "liberationsans-italic.ttf"))
        reg === nothing && return ("DejaVu Sans", "DejaVu Sans")
        return (reg, ita === nothing ? reg : ita)
    end

    # 逐字排版：字距 = 字形 advance + 固定 tracking（原图字距比 Arial 默认宽约 1.5 px）
    function tracked_line!(ax, cx, baseline, str, font; fontsize=24.0, tracking=1.5)
        f = Makie.to_font(font)
        adv = [Makie.FreeTypeAbstraction.get_extent(f, c).advance[1] * fontsize for c in str]
        total = sum(adv) + tracking * (length(str) - 1)
        pen = cx - total / 2
        for (i, c) in enumerate(str)
            text!(ax, pen, Y(baseline); text=string(c), font=font, fontsize=fontsize,
                align=(:left, :baseline), color=BLK)
            pen += adv[i] + tracking
        end
        return nothing
    end

    # 六边形“stealth”箭头头部（平底翼、尖顶、内凹缺口）：
    # (cx, tip) 为尖点，L 头长，w 半宽，N 缺口深度，q 翼底平段宽度
    function stealth_head(cx, tip, L, w, N, q, up)
        s = up ? 1.0 : -1.0
        return Point2f[
            (cx, Y(tip)),
            (cx + w, Y(tip + s * L)),
            (cx + w - q, Y(tip + s * L)),
            (cx, Y(tip + s * N)),
            (cx - w + q, Y(tip + s * L)),
            (cx - w, Y(tip + s * L)),
        ]
    end

    # 五次 Bézier 曲线（上下两支对称，控制点按原图拟合）
    function bez5(cx, cy, n=500)
        t = range(0, 1; length=n)
        pts = Point2f[]
        for ti in t
            x = 0.0
            y = 0.0
            for (j, c) in enumerate(cx)
                b = binomial(5, j - 1) * (1 - ti)^(5 - (j - 1)) * ti^(j - 1)
                x += b * c
                y += b * cy[j]
            end
            push!(pts, Point2f(x, Y(y)))
        end
        return pts
    end

    function create_pitchfork_plot()
        fig = Figure(size=(W, H); backgroundcolor=:white, figure_padding=0)
        ax = Axis(fig[1, 1]; backgroundcolor=:white, limits=(0, W, 0, H), aspect=DataAspect(),
            xgridvisible=false, ygridvisible=false,
            xticksvisible=false, yticksvisible=false,
            xticklabelsvisible=false, yticklabelsvisible=false,
            leftspinevisible=false, rightspinevisible=false,
            topspinevisible=false, bottomspinevisible=false)
        ax.xminorticksvisible[] = false
        ax.yminorticksvisible[] = false

        # 横轴与右端箭头
        cy = 530.74
        lines!(ax, [-1.0, 837.0], [Y(cy), Y(cy)]; color=BLK, linewidth=2.98, linecap=:butt)
        tx, ty = 850.51, 530.56
        poly!(ax, Point2f[
            (tx, Y(ty)),
            (tx - 16.20, Y(ty - 7.00)),
            (tx - 16.20 + 0.26, Y(ty - 7.00)),
            (tx - 13.02, Y(ty)),
            (tx - 16.20 + 0.26, Y(ty + 7.00)),
            (tx - 16.20, Y(ty + 7.00)),
        ]; color=BLK, strokewidth=0)

        # a = 0 刻度线
        lines!(ax, [375.81, 375.81], [Y(509.4), Y(530.8)]; color=BLK, linewidth=1.26, linecap=:butt)

        # 叉点下方的竖直点划线箭头（长划 + 短点，周期 12.815 px）
        xd = 375.84
        for k in 0:13
            c = 319.2 + 12.815 * k
            lines!(ax, [xd, xd], [Y(c - 2.17), Y(c + 2.17)]; color=BLK, linewidth=1.75, linecap=:butt)
        end
        for k in -1:13
            cs = 312.6 + 12.815 * k
            lines!(ax, [xd, xd], [Y(cs - 0.55), Y(cs + 0.55)]; color=BLK, linewidth=1.75, linecap=:butt)
        end
        poly!(ax, Point2f[(375.82, Y(503.61)), (375.82 + 5.25, Y(503.61 - 8.03)),
            (375.82 - 5.25, Y(503.61 - 8.03))]; color=BLK, strokewidth=0)

        # 中央水平线：左半实线，右半方点
        cyy = 279.03
        lines!(ax, [17.84, 375.6], [Y(cyy), Y(cyy)]; color=BLK, linewidth=6.93, linecap=:butt)
        for k in 0:26
            cx = 381.34 + 13.419 * k
            lines!(ax, [cx - 3.5, cx + 3.5], [Y(cyy), Y(cyy)]; color=BLK, linewidth=6.93, linecap=:butt)
        end

        # 从叉点向右分出的上下对称两支（五次 Bézier）
        bx = [375.96, 398.54, 431.41, 591.52, 640.85, 754.32]
        by = [279.21, 381.05, 413.15, 479.43, 508.77, 560.00]
        ym = 279.10
        lines!(ax, bez5(bx, by); color=BLK, linewidth=7.1, linecap=:butt, joinstyle=:round)
        lines!(ax, bez5(bx, [2 * ym - v for v in by]); color=BLK, linewidth=7.1, linecap=:butt,
            joinstyle=:round)

        # 六个粗竖箭头（head 参数按原图拟合：cx, tip, tail, up, L, w, N, q, 杆宽）
        arrows = [
            (205.70, 313.55, 404.90, true, 15.85, 11.02, 8.27, 4.76, 3.94),
            (205.78, 251.29, 153.40, false, 15.59, 11.14, 7.40, 4.76, 4.46),
            (527.97, 138.85, 237.45, true, 15.76, 10.97, 7.79, 4.78, 4.41),
            (465.22, 118.48, 41.45, false, 15.14, 11.30, 7.96, 5.37, 4.80),
            (527.94, 419.24, 327.80, false, 15.59, 11.03, 6.97, 5.00, 4.45),
            (456.11, 447.39, 517.00, true, 14.80, 11.73, 7.87, 5.31, 4.83),
        ]
        for (cx, tip, tail, up, L, w, N, q, sw) in arrows
            poly!(ax, stealth_head(cx, tip, L, w, N, q, up); color=BLK, strokewidth=0)
            lines!(ax, [cx, cx], [Y(tip), Y(tail)]; color=BLK, linewidth=sw, linecap=:butt)
        end

        # 文字（右上方合作分支一组、右下方自私分支一组，底部三个参数标签）
        reg, ita = _pf_fonts()
        tracked_line!(ax, 720.9, 102.25, "“Good”", reg)
        tracked_line!(ax, 723.8, 126.85, "Collaborative", reg)
        tracked_line!(ax, 725.0, 152.55, "Behavior", reg)
        tracked_line!(ax, 725.4, 178.25, "The Stag", ita)
        tracked_line!(ax, 736.6, 423.2, "“Bad”", reg)
        tracked_line!(ax, 735.6, 448.95, "Selfish", reg)
        tracked_line!(ax, 737.0, 473.75, "Behavior", reg)
        tracked_line!(ax, 738.0, 499.5, "The Rabbit", ita)
        tracked_line!(ax, 102.9, 563.5, "a < 0", reg)
        tracked_line!(ax, 378.9, 563.55, "a = 0", reg)
        tracked_line!(ax, 663.5, 563.5, "a > 0", reg)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_pitchfork_plot()
        return fig, _save_png(fig, "bif-pitchfork.png")
    end

    _show_result(main())
end

# ╔═╡ 15eb9d08-1222-47a4-a610-addba334ad24
md"""
## 补充小节：Logistic 方程的初值解族六面板图

复现 `images/bif-logistic.png`（1152×552，透明底）：2×3 六个面板分别取增长率 \$r=-1.0,-0.5,0.0,0.5,1.0,1.5\$，每面板绘出 Logistic 方程 \$dx/dt = r x (1 - x)\$ 在初值 \$x_0 = 0, 0.05, …, 1\$ 下的 21 条解析解 \$x(t)=1/(1+(1/x_0-1)e^{-rt})\$，颜色按 matplotlib `hsv` 色图等分。\$r<0\$ 时解从初值衰减到 0，\$r>0\$ 时趋近于 1，\$r=0\$ 为水平直线族。
坐标轴、刻度、字符格与线宽均按原图逐像素重建：刻度数字用 Source Sans 3 Regular（数字子集），标题与轴末 \$t\$ 用 STIX General 正体/斜体。
"""

# ╔═╡ 369363c4-347c-4079-aef8-ec052bcbd83c
md"""
### Logistic 方程初值解族
"""

# ╔═╡ 97c06244-fb10-44c2-a115-6283b2b172d7
let
    _FIGURE_TMP_READY
    # 复现 images/bif-logistic.png：Logistic 方程 dx/dt = r x (1 - x) 的初值解族（6 面板，2×3，透明底）。
    # 每面板绘解析解 x(t) = 1 / (1 + (1/x0 - 1) e^{-rt})，x0 = 0, 0.05, …, 1（21 条，matplotlib hsv 色图）；
    # 六个面板的 r 依次为 -1.0、-0.5、0.0、0.5、1.0、1.5。
    # 面板原点、刻度（向内 2.4 px）、线宽、字符格（17.25 px）与字形位置均按原图像素量取；
    # 刻度数字用 Source Sans 3 Regular（数字子集），标题与轴末 t 用 STIX General 正体/斜体。

    W, H = 1152, 552
    BLK = RGBf(0, 0, 0)
    Y(y) = H - (y + 0.5)   # 像素行 y（原点左上）→ Makie 纵坐标
    Xc(x) = x + 0.5        # 像素列 x → Makie 横坐标（像素中心约定）

    _FONT_DIR = let
        cands = (normpath(joinpath(@__DIR__, "..", "..", "fonts")),
            normpath(joinpath(pwd(), "fonts")))
        idx = findfirst(isdir, cands)
        idx === nothing ? "" : cands[idx]
    end
    # 像素级复刻例外：字形沿 advance 宽度定位，字体文件即布局参数，不继承统一主题字体。
    # 4 个原字体已合并为单一 book-unified.ttf（重叠字符保留 STIX 字形），度量表见下方。
    F_BOOK = joinpath(_FONT_DIR, "book-unified.ttf")

    # ---------- 布局常量（像素，原点左上） ----------
    XL = (87.74, 440.40, 793.05)   # 左脊 x 中心（三列）
    Y0 = (232.10, 489.80)          # 底脊 / 数据 y = 0 的像素行（两行）
    SX = 25.95                     # px / t
    SY = 160.40                    # px / x
    XR_END = 266.1                 # 底脊右端相对 xl 的偏移
    XL_END = -6.66                 # 底脊左端外伸（t = 0 刻度）
    YT_END = 4.4                   # 左脊下端外伸（x = 0 刻度）
    YT_TOP = -164.65               # 左脊上端相对 y0 的偏移
    SPINE_A = 0.71                 # 轴线 / 刻度不透明度（原图实测覆盖率 0.71 px）
    SPINE_LW = 1.0
    SPINE_COL = RGBAf(0, 0, 0, SPINE_A)
    TICK_LEN = 2.4
    LINE_W = 1.42                  # 解曲线线宽（px）
    ROWS_R = (-1.0, -0.5, 0.0, 0.5, 1.0, 1.5)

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
    MREG = Dict(
        '0' => (0.500, 0.024, 0.452), '1' => (0.500, 0.111, 0.283),
        '5' => (0.500, 0.031, 0.407), '.' => (0.250, 0.070, 0.111),
        '(' => (0.333, 0.048, 0.256), ')' => (0.333, 0.029, 0.256),
        '=' => (0.685, 0.048, 0.589), '\u2212' => (0.685, 0.064, 0.557),
    )
    # 斜体字形（源自 STIXGeneralItalic）：adv, lsb, ink width
    MITA = Dict(
        'x' => (0.444, -0.027, 0.474), 'r' => (0.389, 0.045, 0.367),
        't' => (0.278, 0.038, 0.258),
    )
    # book-unified.ttf 刻度数字：adv, lsb, ink width, ybot, ytop（由 book-unified.ttf 实测）
    MDV = Dict(
        '0' => (0.500, 0.024, 0.452, -0.014, 0.676),
        '1' => (0.500, 0.111, 0.283, 0.0, 0.676),
        '2' => (0.500, 0.029, 0.445, 0.0, 0.676),
        '4' => (0.500, 0.012, 0.461, 0.0, 0.676),
        '6' => (0.500, 0.034, 0.434, -0.014, 0.684),
        '8' => (0.500, 0.056, 0.389, -0.014, 0.676),
        '.' => (0.250, 0.070, 0.111, -0.011, 0.100),
    )

    # ---------- 排版参数 ----------
    EM_M = 28.9                # 数学字形 em（px）
    EM_D = 28.1                # 刻度数字 em（px）
    CELL_D = 17.25             # 刻度数字字符格宽（px）
    G_R_EQ = 0.246             # r → '=' 间距（em，手调以匹配原图 mathtext 间距）
    G_EQ_MINUS = 0.164         # '=' → '−' 间距
    A_MINUS_D = 0.628          # '−' 前进量
    G_EQ_D = 0.422             # '=' → 数字 间距（无负号时）
    XT_PEN = (0.0, 0.444, 0.731, 1.051)   # x ( t ) 笔位
    TITLE_BASE = -176.38       # 标题基线相对 y0
    XT_BASE = -179.45          # x(t) 基线相对 y0
    TLAB_BASE = 9.65           # 轴末 t 基线相对 y0
    TLAB_PENX = 278.2          # 轴末 t 笔位相对 xl
    XLAB_BASE = 21.05          # x 刻度标签基线相对 y0
    TITLE_DX = 129.8           # r = … 墨迹中心相对 xl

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
        return fig, _save_png(fig, "bif-logistic.png")
    end

    _show_result(main())
end

# ╔═╡ fe27cfca-277c-42d5-a3f3-9eb52edc717f
md"""
## 补充小节：鞍结分岔的三个相线子图

复现 `images/bif-saddle-node.png`（615×488，透明底）：对标量方程 \$\dot x = r + x^2\$，在 \$r<0\$、\$r=0\$、\$r>0\$ 三种参数下分别画出 \$\dot x\$ 关于 \$x\$ 的抛物线、\$x\$ 轴流向箭头与不动点。\$r<0\$ 时抛物线与横轴相交两次，左交点为稳定平衡点（实心），右交点为不稳定平衡点（空心）；\$r=0\$ 时两交点在原点合并为半实半空的鞍结；\$r>0\$ 时无不动点。
图中蓝色坐标轴、红色解曲线与不动点、STIX 数学符号及标题/公式框均按原图像素位置与线宽重建。
"""

# ╔═╡ 4416f9c8-7312-4cda-a3f3-a5c84f80cc69
md"""
### 鞍结分岔：\$r<0\$、\$r=0\$、\$r>0\$
"""

# ╔═╡ 0f95c220-7e04-460b-9349-f2030f7ee085
let
    _FIGURE_TMP_READY
    W, H = 615, 488
    BLUE = RGBf(96/255, 135/255, 176/255)
    RED = RGBf(204/255, 30/255, 0.0)
    CURVE_RED = RGBf(178/255, 20/255, 0.0)
    PURPLE = RGBf(0.42, 0.17, 0.58)
    WHITE = RGBf(1, 1, 1)
    Y(y) = H - (y + 0.5)
    Xc(x) = x + 0.5

    FD = let
        cands = (normpath(joinpath(@__DIR__, "..", "..", "fonts")),
            normpath(joinpath(pwd(), "fonts")))
        idx = findfirst(isdir, cands)
        idx === nothing ? "" : cands[idx]
    end
    # 像素级复刻例外：字形沿 advance 宽度定位，字体文件即布局参数，不继承统一主题字体。
    # 4 个原字体已合并为单一 book-unified.ttf（重叠字符保留 STIX 字形），度量表见下方。
    F_BOOK = joinpath(FD, "book-unified.ttf")

    # adv, lsb, ink width, ybot, ytop (em)
    MREG = Dict(
        '0' => (0.500, 0.024, 0.452, -0.014, 0.676),
        '2' => (0.500, 0.029, 0.445, 0.0, 0.676),
        '=' => (0.685, 0.048, 0.589, 0.120, 0.386),
        '<' => (0.685, 0.056, 0.565, -0.024, 0.534),
        '>' => (0.685, 0.056, 0.565, -0.024, 0.534),
        '+' => (0.685, 0.048, 0.588, -0.041, 0.547),
    )
    MITA = Dict(
        'x' => (0.444, -0.027, 0.474, -0.011, 0.441),
        'r' => (0.389, 0.045, 0.367, 0.0, 0.441),
    )

    function gcenter!(ax, cx, cy, ch, font; em, color=RGBf(0, 0, 0))
        m = haskey(MITA, ch) ? MITA[ch] : MREG[ch]
        pen = cx - (m[2] + m[3] / 2) * em
        base = cy + (m[5] + m[4]) / 2 * em
        text!(ax, Xc(pen), Y(base); text=string(ch), font, fontsize=em,
            align=(:left, :baseline), color)
        return nothing
    end

    function gbaseline!(ax, pen, base, ch, font; em, color=RGBf(0, 0, 0))
        text!(ax, Xc(pen), Y(base); text=string(ch), font, fontsize=em,
            align=(:left, :baseline), color)
        return nothing
    end

    function dot!(ax, cx, cy; r=2.0, color=RGBf(0, 0, 0))
        scatter!(ax, [Xc(cx)], [Y(cy)]; marker=:circle, markersize=2r,
            color, strokewidth=0)
    end

    function arrow!(ax, tip, base, cy; half=6.0)
        poly!(ax, Point2f[(Xc(tip), Y(cy)), (Xc(base), Y(cy - half)),
            (Xc(base), Y(cy + half))]; color=BLUE, strokewidth=0)
    end

    function curve_branch!(ax, cx, cy, coef, dmax; n=220, lw=3.0)
        ds = range(0.0, dmax; length=n)
        pts = Point2f[]
        for d in ds
            x = cx + coef[1] * sqrt(d) + coef[2] * d + coef[3] * d^1.5 + coef[4] * d^2
            push!(pts, (Xc(x), Y(cy - d)))
        end
        lines!(ax, pts; color=CURVE_RED, linewidth=lw, linecap=:butt)
    end

    function circle_outline!(ax, cx, cy, r; color=RED, lw=2.0, n=80)
        ts = range(0, 2π; length=n + 1)
        lines!(ax, [Xc(cx + r * cos(t)) for t in ts], [Y(cy + r * sin(t)) for t in ts];
            color, linewidth=lw)
    end

    function split_dot!(ax, cx, cy, r)
        # 红/白各半的合并平衡点：先红圆盘，再覆盖右半白，最后描红边
        scatter!(ax, [Xc(cx)], [Y(cy)]; marker=:circle, markersize=2r,
            color=RED, strokewidth=0)
        scatter!(ax, [Xc(cx)], [Y(cy)]; marker=:circle, markersize=2(r - 0.9),
            color=WHITE, strokewidth=0)
        rin = r - 0.9
        for dy in (-rin):0.45:rin
            hw = sqrt(max(0.0, rin^2 - dy^2))
            lines!(ax, [Xc(cx - hw), Xc(cx)], [Y(cy + dy), Y(cy + dy)];
                color=RED, linewidth=1.1)
        end
        circle_outline!(ax, cx, cy, r; lw=2.0)
    end

    function rounded_box!(ax, x0, x1, y0, y1, rad; color=PURPLE, lw=3.0)
        pts = Point2f[]
        corners = ((x1 - rad, y0 + rad, -π/2, 0.0),
            (x1 - rad, y1 - rad, 0.0, π/2),
            (x0 + rad, y1 - rad, π/2, π),
            (x0 + rad, y0 + rad, π, 3π/2))
        for (cx, cy, a0, a1) in corners
            for t in range(a0, a1; length=15)
                push!(pts, (Xc(cx + rad * cos(t)), Y(cy + rad * sin(t))))
            end
        end
        push!(pts, pts[1])
        lines!(ax, pts; color, linewidth=lw)
    end

    function tracked_line!(ax, pen, baseline, str, font; em, tracking=0.0, color=PURPLE)
        f = Makie.to_font(font)
        for ch in str
            adv = Makie.FreeTypeAbstraction.get_extent(f, ch).advance[1] * em
            text!(ax, Xc(pen), Y(baseline); text=string(ch), font, fontsize=em,
                align=(:left, :baseline), color)
            pen += adv + tracking
        end
        return nothing
    end

    function create_plot()
        fig = Figure(size=(W, H); backgroundcolor=:transparent, figure_padding=0)
        ax = Axis(fig[1, 1]; backgroundcolor=:transparent, limits=(0, W, 0, H),
            aspect=DataAspect(), xgridvisible=false, ygridvisible=false,
            xticksvisible=false, yticksvisible=false,
            xticklabelsvisible=false, yticklabelsvisible=false,
            leftspinevisible=false, rightspinevisible=false,
            topspinevisible=false, bottomspinevisible=false)
        ax.xminorticksvisible[] = false
        ax.yminorticksvisible[] = false

        # 坐标轴（两条横轴各带左右箭头；r<0 的横轴另有中间向左箭头）
        for (x0, x1, cy) in ((7.0, 197.0, 184.7), (342.0, 539.0, 256.6), (144.0, 341.0, 464.6))
            lines!(ax, [Xc(x0), Xc(x1)], [Y(cy), Y(cy)]; color=BLUE, linewidth=2.0)
            arrow!(ax, x0, x0 + 17.0, cy; half=6.5)
            arrow!(ax, x1, x1 - 17.0, cy; half=6.5)
        end
        for (cx, y0, y1) in ((98.7, 73.0, 277.0), (440.2, 107.0, 311.0), (242.4, 293.0, 495.0))
            lines!(ax, [Xc(cx), Xc(cx)], [Y(y0), Y(y1)]; color=BLUE, linewidth=2.0)
        end
        arrow!(ax, 89.0, 106.0, 184.7; half=6.5)

        # 三条曲线：x = cx + b1√d + b2 d + b3 d^{3/2} + b4 d²，d = cy - y
        curve_branch!(ax, 102.0, 218.5, (-5.291191, -0.177158, 0.012386, -0.000720), 150.0)
        curve_branch!(ax, 102.0, 218.5, (4.081394, 0.335389, -0.023597, 0.000938), 150.0)
        curve_branch!(ax, 440.5, 256.5, (-5.273960, -0.270134, 0.031553, -0.001661), 145.0)
        curve_branch!(ax, 440.5, 256.5, (7.852088, -0.423335, 0.034821, -0.000638), 145.0)
        curve_branch!(ax, 244.0, 449.5, (-4.632010, -0.311794, 0.022909, -0.001015), 149.0)
        curve_branch!(ax, 244.0, 449.5, (4.658421, 0.267840, -0.021305, 0.000948), 149.0)

        # 不动点：r<0 时稳定实心 + 不稳定空心；r=0 时两半合并
        scatter!(ax, [Xc(66.5)], [Y(184.5)]; marker=:circle, markersize=13.0,
            color=RED, strokewidth=0)
        scatter!(ax, [Xc(133.0)], [Y(184.5)]; marker=:circle, markersize=15.0,
            color=WHITE, strokecolor=RED, strokewidth=2.0)
        split_dot!(ax, 440.0, 256.5, 9.0)

        # 数学符号（STIX）
        for (cx, cy, dx, dy) in ((77.5, 94.5, 82.5, 76.0),
            (420.5, 166.5, 423.0, 148.0),
            (222.5, 342.5, 225.5, 324.5))
            gcenter!(ax, cx, cy, 'x', F_BOOK; em=46.0)
            dot!(ax, dx, dy; r=2.2)
        end
        for (cx, cy) in ((189.0, 212.5), (535.0, 286.5), (332.5, 435.0))
            gcenter!(ax, cx, cy, 'x', F_BOOK; em=46.0)
        end
        # r < 0
        gcenter!(ax, 9.0, 32.0, 'r', F_BOOK; em=40.0)
        gcenter!(ax, 39.0, 32.0, '<', F_BOOK; em=32.0)
        gcenter!(ax, 70.5, 27.0, '0', F_BOOK; em=41.0)
        # r = 0
        gcenter!(ax, 531.5, 180.5, 'r', F_BOOK; em=43.0)
        lines!(ax, [Xc(553.0), Xc(573.0)], [Y(176.5), Y(176.5)]; color=RGBf(0, 0, 0), linewidth=2.6)
        lines!(ax, [Xc(553.0), Xc(573.0)], [Y(181.5), Y(181.5)]; color=RGBf(0, 0, 0), linewidth=2.6)
        gcenter!(ax, 594.0, 174.5, '0', F_BOOK; em=43.0)
        # r > 0
        gcenter!(ax, 382.5, 438.5, 'r', F_BOOK; em=43.0)
        gcenter!(ax, 414.0, 438.5, '>', F_BOOK; em=34.0)
        gcenter!(ax, 445.0, 433.0, '0', F_BOOK; em=43.0)
        # 公式框内 ẋ = r + x²
        gcenter!(ax, 449.5, 45.0, 'x', F_BOOK; em=42.0)
        dot!(ax, 448.5, 27.5; r=2.7)
        lines!(ax, [Xc(470.0), Xc(489.0)], [Y(42.5), Y(42.5)]; color=RGBf(0, 0, 0), linewidth=2.4)
        lines!(ax, [Xc(470.0), Xc(489.0)], [Y(47.5), Y(47.5)]; color=RGBf(0, 0, 0), linewidth=2.4)
        gcenter!(ax, 510.5, 45.5, 'r', F_BOOK; em=42.0)
        gcenter!(ax, 539.0, 45.0, '+', F_BOOK; em=34.0)
        gcenter!(ax, 571.5, 45.0, 'x', F_BOOK; em=42.0)
        gcenter!(ax, 590.0, 28.0, '2', F_BOOK; em=29.0)

        # 标题、下划线、公式框
        text!(ax, Xc(111.0), Y(37.0); text="Saddle-Node bifurcation", font=F_BOOK,
            fontsize=21.0, align=(:left, :baseline), color=PURPLE)
        lines!(ax, [Xc(112.0), Xc(365.5)], [Y(40.3), Y(40.3)]; color=PURPLE,
            linewidth=2.6)
        rounded_box!(ax, 428.5, 612.0, 1.5, 75.5, 13.0; lw=4.0)
        return fig
    end

    function main()
        book_theme!()
        fig = create_plot()
        return fig, _save_png(fig, "bif-saddle-node.png")
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ f62a4e65-f62a-5f5f-a81a-0e5495730716
# ╔═╡ 02775b6d-cf19-5816-81c8-03fb57b8500e
# ╔═╡ 509a0b37-32f7-5718-a1fd-9da646f4a12d
# ╔═╡ 70dbc694-64cf-5289-88e1-7c372fe0941a
# ╔═╡ 5de2a2e4-12da-5e7e-b867-ee269dbf559d
# ╔═╡ 1e8cbeb9-66bd-5aff-b587-599a1686c8f4
# ╔═╡ 45812e86-958a-52db-b166-3037ab52c50f
# ╔═╡ 19e3f347-d2d8-5289-bc98-2eb0e3849b65
# ╔═╡ 8022e9bb-40c3-5a97-91c1-7950ede823de
# ╔═╡ 9b129bee-81ca-5d47-815e-96a434df0774
# ╔═╡ a3f9a959-d025-59d4-bbcd-b961fd7ce4b9
# ╔═╡ bd978dfa-2976-5641-83ab-1118c4b600fa
# ╔═╡ 88bce1e6-af80-5ff4-9b38-2b0f7cee89d4
# ╔═╡ 2bcb7d7c-1908-56a4-bb8d-2b591c6552c3
# ╔═╡ ac517e68-4fee-5fa2-8e01-49562ef80e5e
# ╔═╡ bc89f9f2-a0a4-505e-8133-84426152589a
# ╔═╡ f080fa40-9fc0-55ce-811f-741b739c4011
# ╔═╡ 15b624d8-a962-5178-974b-07f3995568e6
# ╔═╡ 4b4215dd-c1eb-5076-88c0-47ea450d85cb
# ╔═╡ 04054760-e7a3-522e-b5e2-a5ea107dabff
# ╔═╡ 2deae49a-33a9-510c-82b6-a294614ae3da
# ╔═╡ e9d5c7b6-c450-553d-9b4f-017c72612878
# ╔═╡ 03cac415-1e44-5f12-bdc8-2204abe4248d
# ╔═╡ 5da7cb3f-186f-5d67-b732-9da51129e6d5
# ╔═╡ d035984d-6b0f-5784-a835-0f2198ebd741
# ╔═╡ e8191ee6-5e7c-50ae-a04c-100cc8d38817
# ╔═╡ a8a2e4fa-babf-5af0-95b7-1c11c9caf8bc
# ╔═╡ bc8ce184-1bff-528d-bcc8-2d9991510e32
# ╔═╡ 47dbad06-ee73-4693-93ef-b40cdd858eff
# ╔═╡ 0db4a433-fbba-4101-8cf4-b746d6a931af
# ╔═╡ 93d59f4e-4736-4dee-aa04-47af15bdc75c
# ╔═╡ aee99414-7148-43de-b09b-f149b2e786ef
# ╔═╡ 51a42e21-9497-49e2-a672-83de6cb3fd29
# ╔═╡ 7c741f0c-4866-47a5-bad3-5a1e12ea6b04
# ╔═╡ b9222784-42ed-4130-b603-c6ce1e83a78c
# ╔═╡ e8fecbfb-28e8-4c30-a153-1f559367d608
# ╔═╡ fc1e17cb-aa3a-42c4-af51-861a001facd2
# ╔═╡ c8439fc1-dae9-4103-aadf-6ed4abcb7f41
# ╔═╡ a4ec11f4-5ad4-4de4-ab04-0d66dc1252df
# ╔═╡ 9c9c3406-11ed-4025-9067-9c36a929ac5c
# ╔═╡ 2c541bd4-ac95-4b83-b4f0-c98e72b47a09
# ╔═╡ 988e8652-a2f7-4436-a261-5a91bf6d2892
# ╔═╡ 00ab41a1-c9b9-4b4d-9ba2-6beec6a579fe
# ╔═╡ c7732267-e89f-4646-9d12-4810f3ce0c94
# ╔═╡ 6ba5b8c8-f453-4bc3-b346-1659046a60a1
# ╔═╡ 15eb9d08-1222-47a4-a610-addba334ad24
# ╔═╡ 369363c4-347c-4079-aef8-ec052bcbd83c
# ╔═╡ 97c06244-fb10-44c2-a115-6283b2b172d7
# ╔═╡ fe27cfca-277c-42d5-a3f3-9eb52edc717f
# ╔═╡ 4416f9c8-7312-4cda-a3f3-a5c84f80cc69
# ╔═╡ 0f95c220-7e04-460b-9349-f2030f7ee085
