### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 10
#> section = 1
#> order = 10
#> title = "第 10 章 离散型混沌"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ aabe3fa2-d1b7-5970-bd31-4c4525e5efc3
md"""
# 第 10 章 离散型混沌

对应 Typst 源文件：`10-离散型混沌.typ`。

代码来源：`julia/ch10_*.jl`（共 8 个脚本）。
"""

# ╔═╡ d31be435-2211-59d8-9130-3976be1b632f
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ fa7c3d2d-3e84-5579-88bf-b3a2672ad684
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

# ╔═╡ 5a5d42f5-c672-550d-9746-fce92cb12259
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

# ╔═╡ 6afbda63-b553-56cc-a008-a43836e0a9ca
md"""
### `ch10_cobweb.jl`
"""

# ╔═╡ e0554496-4a03-5f58-a2da-2b163ae87571
let
    _FIGURE_TMP_READY
    # Logistic 映射蛛网图 + 时间序列
    # 运行（仓库根目录）：julia --project julia/ch10_cobweb.jl
    # 输出：images/cobweb.png


    function main()
        book_theme!()
        r, x_init, steps = 4.0, 0.01, 50
        T_series, X_series, T_curve, X_curve = prepare_cobweb_data(r, x_init, steps)

        fig = Figure(size=(960, 420))
        ax1 = Axis(fig[1, 1]; xlabel="x", ylabel="T(x)", limits=(0, 1, 0, 1.1))
        x, y = x_init, 0.0
        for _ in 1:steps
            yn = logistic_map(x, r)
            lines!(ax1, [x, x], [y, yn]; color=:blue, linewidth=0.5)
            lines!(ax1, [x, yn], [yn, yn]; color=:blue, linewidth=0.5)
            x, y = yn, yn
        end
        lines!(ax1, T_curve, X_curve; color=:black)
        lines!(ax1, T_curve, T_curve; color=:grey)

        ax2 = Axis(fig[1, 2]; xlabel="t", ylabel="x", limits=(0, steps, 0, 1.1))
        lines!(ax2, T_series, X_series; color=:blue)
        scatter!(ax2, T_series, X_series; color=:black, markersize=3)
        return fig, Dynamics.save(fig, "cobweb")
    end

    _show_result(main())
end

# ╔═╡ 1d4b3a86-cd30-5896-be4b-7a88e3d40026
md"""
### `ch10_feigenbaum.jl`
"""

# ╔═╡ f5f5e3d7-9005-589d-9d0f-3e94b61d12bf
let
    _FIGURE_TMP_READY
    # Feigenbaum 分岔图：对 μ 扫描 Logistic 映射的 attractor 点
    # 运行（仓库根目录）：julia --project julia/ch10_feigenbaum.jl
    # 输出：images/feigenbaum.png


    function main()
        book_theme!()
        rs = range(0.0, 4.0; length=2000)
        xs = Float64[]
        ys = Float64[]
        for r in rs
            x = 0.1
            for _ in 1:500
                x = logistic_map(x, r)
            end
            for _ in 1:50
                x = logistic_map(x, r)
                push!(xs, r)
                push!(ys, x)
            end
        end

        fig = Figure(size=(680, 460))
        ax = Axis(fig[1, 1]; xlabel="μ", ylabel="x")
        # SVG 散点抽样：每 10 点取 1 点，保持分岔结构同时控制文件体积
        idx = 1:10:length(xs)
        scatter!(ax, xs[idx], ys[idx]; color=:red, markersize=1.0)
        return fig, Dynamics.save(fig, "feigenbaum")
    end

    _show_result(main())
end

# ╔═╡ f576cceb-b8ec-513f-9353-cb35c1d3d582
md"""
### `ch10_gauss_map.jl`
"""

# ╔═╡ 958753e0-a3df-5f60-b8f8-6640d9fd24a3
let
    _FIGURE_TMP_READY
    # Gauss 映射分岔图：x_{n+1} = exp(-α·x_n²) + β，β ∈ [-1, 1]，α = 4
    # 运行（仓库根目录）：julia --project julia/ch10_gauss_map.jl
    # 输出：images/gaussian-map.png
    #
    # α = 4 时结构逐项吻合——
    # β≈-0.82 首次倍增、周期 2 支上下各出现透镜形气泡（β≈-0.6..-0.42）、
    # 大叶形包络峰 x≈1.06（β≈0.1）、β≈0.45 反倍频级联并回单支、右端升至 x≈1.0。
    # 原图无混沌带，对应正文"周期气泡与去倍增"一节；α 取 10 才出现混沌带，
    # 但那时左半支结构与旧图不符，故按旧图定 α = 4。
    # 逐点 scatter 存 SVG 会产生数十万个 <circle>，故沿用 mandelbrot 脚本的
    # PNG + base64 内嵌外壳。


    ALPHA = 4.0
    B_LO, B_HI = -1.0, 1.0
    N_B = 1200      # β 采样数
    N_DISCARD = 400 # 每个 β 丢弃的瞬态迭代
    N_KEEP = 300    # 每个 β 记录的轨道点

    function main()
        g(x, beta) = exp(-ALPHA * x * x) + beta

        xs = Float64[]
        ys = Float64[]
        sizehint!(xs, N_B * N_KEEP)
        sizehint!(ys, N_B * N_KEEP)
        for beta in range(B_LO, B_HI; length=N_B)
            x = 0.3
            for _ in 1:N_DISCARD
                x = g(x, beta)
                abs(x) > 50 && break   # 发散防护（该参数域实际有界）
            end
            for _ in 1:N_KEEP
                x = g(x, beta)
                push!(xs, beta)
                push!(ys, x)
            end
        end

        fig = Figure(size=(1000, 760))
        ax = Axis(fig[1, 1]; xlabel=rich("β"), ylabel="x",
            limits=(B_LO, B_HI, -0.5, 1.5),
            xticks=collect(range(-1.0, 1.0; step=0.25)),
            yticks=collect(range(-0.5, 1.5; step=0.25)),
            xticklabelsize=15, yticklabelsize=15,
            xlabelsize=17, ylabelsize=17)
        # 原图刻度两位小数
        ax.xtickformat = v -> [@sprintf("%.2f", s) for s in v]
        ax.ytickformat = v -> [@sprintf("%.2f", s) for s in v]
        scatter!(ax, xs, ys; markersize=1.1, color=RGBf(0.86, 0.08, 0.14))

        path = Dynamics.save_png!(fig, "gaussian-map"; px=2)
        return fig, path
    end

    _show_result(main())
end

# ╔═╡ 04b57c3f-ff97-5044-a0cd-db33f10895f9
md"""
### `ch10_ind_lyapunov.jl`
"""

# ╔═╡ 940bc93b-696b-5928-906d-1010f3bb7230
let
    _FIGURE_TMP_READY
    # Logistic 映射吸引子带与 Lyapunov 指数 λ(μ) 对照（μ ∈ [3, 4]）
    # 复现 images/logistic-lyapunov.png 原图版式：标题 + 红散点 + 黑色实线 λ=0 + 蓝曲线 + 右下 legend
    # 运行（仓库根目录）：julia --project julia/ch10_ind_lyapunov.jl
    # 输出：images/logistic-lyapunov.png（散点多，PNG+base64 壳，同 gaussian-map）
    # 注：更早版本 μs 误扫到 23（步距 20/n 而非 1/n），λ 曲线与横轴错位，本版本数据已修正


    function main()
        book_theme!()
        μs = range(3.0, 4.0; length=1601)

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

        fig = Figure(size=(760, 540))
        ax = Axis(fig[1, 1];
            title="Logistic map versus Lyapunov exponent",
            xlabel="μ",
            limits=((3.0, 4.0), (-1.0, 1.0)),
            xticks=collect(range(3.0, 4.0; step=0.2)),
            yticks=collect(range(-1.0, 1.0; step=0.25)),
            xticklabelsize=15, yticklabelsize=15,
            titlesize=17, xlabelsize=17,
            xgridvisible=false, ygridvisible=false)
        # 原图刻度格式：x 一位小数、y 两位小数
        ax.xtickformat = xs -> [@sprintf("%.1f", v) for v in xs]
        ax.ytickformat = ys -> [@sprintf("%.2f", v) for v in ys]

        # 吸引子带（红细点，同原图）
        scatter!(ax, xs_all, attr_all; color=:red, markersize=2,
            label="Logistic map")
        # λ=0：黑色实线（原图样式）
        lines!(ax, [3.0, 4.0], [0.0, 0.0]; color=:black, linewidth=1.2)
        # Lyapunov 指数曲线（蓝）
        lines!(ax, collect(μs), λs; color=:blue, linewidth=1.4,
            label="Lyapunov exponent")

        axislegend(ax; position=:rb, framevisible=false, labelsize=15)

        path = Dynamics.save_png!(fig, "logistic-lyapunov"; px=2)
        return fig, path
    end

    _show_result(main())
end

# ╔═╡ 37592063-3b95-537f-9fbd-884c31d5594d
md"""
### `ch10_map_henon.jl`
"""

# ╔═╡ 20a436f2-3765-5d3f-8c18-b750abd75f5d
let
    _FIGURE_TMP_READY
    # Hénon 映射吸引子散点图
    # 运行（仓库根目录）：julia --project julia/ch10_map_henon.jl
    # 输出：images/henon-map.png


    function main()
        book_theme!()
        a, b = 1.2, 0.4
        x0 = ((1 - b) / 2, (1 - b) / 2)
        _, _ = iterate_map_2d(henon, x0, 100, (a=a, b=b))  # warmup，丢弃（与 python 一致）
        X, Y = iterate_map_2d(henon, x0, 10000, (a=a, b=b))

        fig = Figure(size=(620, 480))
        ax = Axis(fig[1, 1]; xlabel="x", ylabel="y")
        idx = 1:3:length(X)
        scatter!(ax, X[idx], Y[idx]; color=:blue, markersize=1)
        return fig, Dynamics.save(fig, "henon-map")
    end

    _show_result(main())
end

# ╔═╡ 7f50dcd3-0c79-57f2-967e-90b52763fbdb
md"""
### `ch10_map_henon_lyapunov.jl`
"""

# ╔═╡ 04ce7c64-afc4-50ab-ae71-81e85afd59fb
let
    _FIGURE_TMP_READY
    # Hénon 映射的 Lyapunov 指数（QR 法）
    # 运行（仓库根目录）：julia --project julia/ch10_map_henon_lyapunov.jl
    # 输出：终端打印 h1, h2
    # 注：有限 490 步的混沌轨道对浮点舍入敏感，数值与原书注释可能有 1% 量级差异。


    function main()
        h1, h2 = compute_henon_lyapunov_exponents()
        println("h_1 = $h1")
        println("h_2 = $h2")
        return h1, h2
    end

    _show_result(main())
end

# ╔═╡ 185500a7-b70c-5b2e-8b7b-4fc89d9da304
md"""
### `ch10_map_logistic.jl`
"""

# ╔═╡ 12f60bfa-b49f-5877-a62a-ae7b03b8077f
let
    _FIGURE_TMP_READY
    # Logistic 映射 f(x)=μx(1-x) 示意：纯抛物线（按 μ=4 画，顶点即 μ/4），L 形轴框
    # 复现 images/logistic.png 原图版式
    # 运行（仓库根目录）：julia --project julia/ch10_map_logistic.jl
    # 输出：images/logistic.png


    function main()
        book_theme!()
        f(x) = 4.0 * x * (1 - x)

        fig = Figure(size=(520, 430))
        ax = Axis(fig[1, 1]; xlabel="x", ylabel=rich("f", subscript("μ")),
            limits=((-0.07, 1.1), (-0.07, 1.16)),
            xticks=[1], yticks=[],
            xticklabelsize=16, ylabelsize=17, xlabelsize=17,
            rightspinevisible=false, topspinevisible=false,
            spinewidth=1.0, ygridvisible=false, xgridvisible=false)

        rg = range(0, 1, 300)
        lines!(ax, rg, f.(rg); color=:black, linewidth=1.4)

        # y 轴顶端 μ/4 标注（原图置于轴顶上方）
        text!(ax, Point2f(0.005, 1.02); text="μ / 4",
            align=(:left, :bottom), fontsize=17)
        # 原点 0（两轴共用起点，置于原点左下）
        text!(ax, Point2f(-0.012, -0.015); text="0",
            align=(:right, :top), fontsize=15)

        return fig, Dynamics.save(fig, "logistic")
    end

    _show_result(main())
end

# ╔═╡ 31239db5-9277-589b-a2ee-e2a40f7de60b
md"""
### `ch10_map_tent_plot.jl`
"""

# ╔═╡ 4fbf9118-0e39-56a6-acae-73316c203cbb
let
    _FIGURE_TMP_READY
    # 帐篷映射 f_t(x) 示意图（μ=2 满幅帐篷）：折线 + 无框轴 + μ/2 顶标
    # 运行（仓库根目录）：julia --project julia/ch10_map_tent_plot.jl
    # 输出：images/tent.png


    function main()
        book_theme!()

        fig = Figure(size=(480, 400))
        ax = Axis(fig[1, 1]; limits=((-0.07, 1.12), (-0.16, 1.18)))
        hidedecorations!(ax)
        ax.leftspinevisible = ax.rightspinevisible = false
        ax.topspinevisible = ax.bottomspinevisible = false

        # 轴：左竖线 + 底横线（原图无箭头）
        lines!(ax, [0.0, 0.0], [-0.01, 1.12]; color=:black, linewidth=1.3)
        lines!(ax, [-0.01, 1.04], [0.0, 0.0]; color=:black, linewidth=1.3)

        # 帐篷折线（μ = 2）
        lines!(ax, [0.0, 0.5], [0.0, 1.0]; color=:black, linewidth=1.7)
        lines!(ax, [0.5, 1.0], [1.0, 0.0]; color=:black, linewidth=1.7)

        # 标签
        text!(ax, Point2f(0.012, 1.055); text="μ / 2", fontsize=17,
            align=(:left, :bottom))
        text!(ax, Point2f(-0.05, 0.52); text="T", fontsize=18,
            align=(:center, :center), rotation=pi / 2)
        text!(ax, Point2f(-0.015, -0.02); text="0", fontsize=15,
            align=(:right, :top))
        text!(ax, Point2f(1.04, -0.02); text="1", fontsize=15,
            align=(:center, :top))
        text!(ax, Point2f(0.5, -0.095); text="x", fontsize=17,
            align=(:center, :top))

        return fig, Dynamics.save(fig, "tent")
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ aabe3fa2-d1b7-5970-bd31-4c4525e5efc3
# ╔═╡ d31be435-2211-59d8-9130-3976be1b632f
# ╔═╡ fa7c3d2d-3e84-5579-88bf-b3a2672ad684
# ╔═╡ 5a5d42f5-c672-550d-9746-fce92cb12259
# ╔═╡ 6afbda63-b553-56cc-a008-a43836e0a9ca
# ╔═╡ e0554496-4a03-5f58-a2da-2b163ae87571
# ╔═╡ 1d4b3a86-cd30-5896-be4b-7a88e3d40026
# ╔═╡ f5f5e3d7-9005-589d-9d0f-3e94b61d12bf
# ╔═╡ f576cceb-b8ec-513f-9353-cb35c1d3d582
# ╔═╡ 958753e0-a3df-5f60-b8f8-6640d9fd24a3
# ╔═╡ 04b57c3f-ff97-5044-a0cd-db33f10895f9
# ╔═╡ 940bc93b-696b-5928-906d-1010f3bb7230
# ╔═╡ 37592063-3b95-537f-9fbd-884c31d5594d
# ╔═╡ 20a436f2-3765-5d3f-8c18-b750abd75f5d
# ╔═╡ 7f50dcd3-0c79-57f2-967e-90b52763fbdb
# ╔═╡ 04ce7c64-afc4-50ab-ae71-81e85afd59fb
# ╔═╡ 185500a7-b70c-5b2e-8b7b-4fc89d9da304
# ╔═╡ 12f60bfa-b49f-5877-a62a-ae7b03b8077f
# ╔═╡ 31239db5-9277-589b-a2ee-e2a40f7de60b
# ╔═╡ 4fbf9118-0e39-56a6-acae-73316c203cbb
