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

代码来源：`julia/ch05/ch05_*.jl`（共 20 个脚本）。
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_hopf.jl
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_logistic.jl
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_opinion.jl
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_pitchfork_logistic.jl
    # 输出：images/bif-pitchfork-logistic.png


    """二分法求根"""
    function bifurcation()
        a_vals = collect(range(1.0, 0.1; length=10))
        h_vals = collect(range(1.0, 0.01; length=100))
        x_vals = collect(range(0.01, 1.0; length=100))
        stable_x, stable_y, unstable_x, unstable_y = Float64[], Float64[], Float64[], Float64[]

        for a in a_vals, h in h_vals
            values = logistic.(x_vals, h, a)
            crossings = [x_vals[i+1] for i in firstindex(values):(lastindex(values)-1)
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_pitchfork_opinion.jl
    # 输出：images/bif-pitchfork-opinion.png


    function pitchfork(a_vals, x_vals)
        stable_x, stable_y, unstable_x, unstable_y = Float64[], Float64[], Float64[], Float64[]
        for a in a_vals
            values = opinion.(x_vals, a)
            crossings = [x_vals[i+1] for i in firstindex(values):(lastindex(values)-1)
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_saddle.jl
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_saddle_budworm_3d.jl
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_saddle_lac.jl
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_snic.jl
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_trans_allee.jl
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bistability1.jl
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
    # 运行（仓库根目录）：julia --project julia/ch05/ch05_bistability2.jl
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
"""

# ╔═╡ 0db4a433-fbba-4101-8cf4-b746d6a931af
md"""
### 势阱

源码与出图脚本：`julia/ch05/ch05_bif_potential.jl`（输出 `images/bif-potential.png`）。
"""

# ╔═╡ aee99414-7148-43de-b09b-f149b2e786ef
md"""
### Logistic 映射：倍周期分岔图（`pop.ipynb`）

源码与出图脚本：`julia/ch05/ch05_bif_map_logistic.jl`（输出 `images/bif-map-logistic.png`）。
"""

# ╔═╡ 7c741f0c-4866-47a5-bad3-5a1e12ea6b04
md"""
### Logistic 映射：典型参数时间序列（`pop.ipynb`）

源码与出图脚本：`julia/ch05/ch05_bif_logistic_map.jl`（输出 `images/bif-logistic-map.png`）。
"""

# ╔═╡ e8fecbfb-28e8-4c30-a153-1f559367d608
md"""
## 补充小节：不动点稳定性与 Allee 效应
"""

# ╔═╡ fc1e17cb-aa3a-42c4-af51-861a001facd2
md"""
### 逻辑斯蒂增长的不动点与稳定性

源码与出图脚本：`julia/ch05/ch05_bif_fixed_logistic.jl`（输出 `images/bif-fixed-logistic.png`）。
"""

# ╔═╡ a4ec11f4-5ad4-4de4-ab04-0d66dc1252df
md"""
### 稳定与不稳定平衡的势阱示意

源码与出图脚本：`julia/ch05/ch05_bif_fixed_stability.jl`（输出 `images/bif-fixed-stability.png`）。
"""

# ╔═╡ 2c541bd4-ac95-4b83-b4f0-c98e72b47a09
md"""
### Allee 效应的不动点

源码与出图脚本：`julia/ch05/ch05_bif_fixed_allee.jl`（输出 `images/bif-fixed-allee.png`）。
"""

# ╔═╡ 00ab41a1-c9b9-4b4d-9ba2-6beec6a579fe
md"""
## 补充小节：分岔课件中的叉式分岔示意图
"""

# ╔═╡ c7732267-e89f-4646-9d12-4810f3ce0c94
md"""
### 合作与自私的叉式分岔

源码与出图脚本：`julia/ch05/ch05_bif_pitchfork.jl`（输出 `images/bif-pitchfork.png`）。
"""

# ╔═╡ 15eb9d08-1222-47a4-a610-addba334ad24
md"""
## 补充小节：Logistic 方程的初值解族六面板图
"""

# ╔═╡ 369363c4-347c-4079-aef8-ec052bcbd83c
md"""
### Logistic 方程初值解族

源码与出图脚本：`julia/ch05/ch05_bif_logistic.jl`（输出 `images/bif-logistic.png`）。
"""

# ╔═╡ fe27cfca-277c-42d5-a3f3-9eb52edc717f
md"""
## 补充小节：鞍结分岔的三个相线子图
"""

# ╔═╡ 4416f9c8-7312-4cda-a3f3-a5c84f80cc69
md"""
### 鞍结分岔：\$r<0\$、\$r=0\$、\$r>0\$

源码与出图脚本：`julia/ch05/ch05_bif_saddle_node.jl`（输出 `images/bif-saddle-node.png`）。
"""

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
# ╔═╡ aee99414-7148-43de-b09b-f149b2e786ef
# ╔═╡ 7c741f0c-4866-47a5-bad3-5a1e12ea6b04
# ╔═╡ e8fecbfb-28e8-4c30-a153-1f559367d608
# ╔═╡ fc1e17cb-aa3a-42c4-af51-861a001facd2
# ╔═╡ a4ec11f4-5ad4-4de4-ab04-0d66dc1252df
# ╔═╡ 2c541bd4-ac95-4b83-b4f0-c98e72b47a09
# ╔═╡ 00ab41a1-c9b9-4b4d-9ba2-6beec6a579fe
# ╔═╡ c7732267-e89f-4646-9d12-4810f3ce0c94
# ╔═╡ 15eb9d08-1222-47a4-a610-addba334ad24
# ╔═╡ 369363c4-347c-4079-aef8-ec052bcbd83c
# ╔═╡ fe27cfca-277c-42d5-a3f3-9eb52edc717f
# ╔═╡ 4416f9c8-7312-4cda-a3f3-a5c84f80cc69
