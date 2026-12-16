### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 2
#> section = 1
#> order = 2
#> title = "第 2 章 种群与极限环"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ f40adb41-d2ca-50c9-a3f1-11a215dcb872
md"""
# 第 2 章 种群与极限环

对应 Typst 源文件：`02-种群与极限环.typ`。

代码来源：`julia/ch02_*.jl`（共 6 个脚本）。
"""

# ╔═╡ f4ed2082-5d28-5500-8f79-b408004aacf9
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ c09ee0f4-58c9-5d4f-9398-0ccaa46df56c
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

# ╔═╡ 5f1ebcae-1be7-510a-bbad-b9a08fda8f05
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

# ╔═╡ 02279588-6e6e-53fd-bca2-4f83e1f107c9
md"""
### `ch02_growth_rate.jl`
"""

# ╔═╡ cca60b86-3a9a-5cee-9894-77d37d15fc0e
let
    _FIGURE_TMP_READY
    # 步长对 Euler 轨迹的影响（Lotka-Volterra 默认系数）
    # 运行（仓库根目录）：julia --project julia/ch02_growth_rate.jl
    # 输出：images/growth-rate.png


    function create_growth_rate_comparison_plot()
        xy_range = (0.0, 100.0, 0.0, 100.0)
        X, Y = gen_mesh(xy_range, 15)
        U, V = lotka_volterra((X, Y), 0.0)  # 两参数便捷形式用 python 默认系数

        step_sizes = (0.01, 0.1)
        u0 = [80.0, 60.0]
        n_steps = 10000
        p = (a=0.5, b=0.01, c=0.2, d=0.005)

        fig = Figure(size=(780, 380))
        axs = [Axis(fig[1, i]; title="δt = $step") for (i, step) in enumerate(step_sizes)]

        for (ax, step) in zip(axs, step_sizes)
            traj, _ = euler_fixed(lotka_volterra, u0, p, step, n_steps)
            scatter!(ax, traj[1, :], traj[2, :]; markersize=1.5, color="#1f77b4")
            vector_field!(ax, X, Y, U, V)
        end

        return fig, axs
    end

    function main()
        book_theme!()
        fig, _ = create_growth_rate_comparison_plot()
        return fig, Dynamics.save(fig, "growth-rate")
    end

    _show_result(main())
end

# ╔═╡ ab015160-3423-5118-9111-465c58efde98
md"""
### `ch02_holling_tanner.jl`
"""

# ╔═╡ 2d2d6968-16f2-55e5-8d1e-d9b4864304be
let
    _FIGURE_TMP_READY
    # Holling-Tanner 捕食-被捕食系统：时间序列与相图
    # 运行（仓库根目录）：julia --project julia/ch02_holling_tanner.jl
    # 输出：images/holling-tanner.png


    function create_holling_tanner_plot()
        tspan = (0.0, 200.0)
        p = (K=7.0, α=6 / 7, c=0.2)
        traj, ts = solve_traj(Holling_Tanner, [7.0, 0.1], p, tspan, 1000)
        # traj 为 2×1000：第 1 行猎物，第 2 行捕食者

        fig = Figure(size=(780, 340))
        ax1 = Axis(fig[1, 1]; xlabel="Time", title="Time Series")
        ax2 = Axis(fig[1, 2]; xlabel="x", ylabel="y", title="Phase Portrait")

        lines!(ax1, ts, traj[1, :]; color=:red, label="prey")
        lines!(ax1, ts, traj[2, :]; color=:blue, label="predator")
        axislegend(ax1; position=:rt)

        lines!(ax2, traj[1, :], traj[2, :]; color=:blue)

        return fig, (ax1, ax2)
    end

    function main()
        book_theme!()
        fig, _ = create_holling_tanner_plot()
        return fig, Dynamics.save(fig, "holling-tanner")
    end

    _show_result(main())
end

# ╔═╡ da198423-2c9b-59e1-9317-3fae85fd5e68
md"""
### `ch02_logistic_eq.jl`
"""

# ╔═╡ a0025c62-9ddd-5a61-b8dd-e726a1f7c2ea
let
    _FIGURE_TMP_READY
    # Logistic 方程：不同初值的增长曲线
    # 运行（仓库根目录）：julia --project julia/ch02_logistic_eq.jl
    # 输出：images/logistic-eq.png


    TRAJ_COLORS = ("#1f77b4", "#ff7f0e", "#2ca02c")

    function create_logistic_equation_plot()
        x_inits = (1, 50, 200)
        tspan = (0.0, 200.0)
        p = (r=0.05, K=100.0)

        fig = Figure(size=(540, 420))
        ax = Axis(fig[1, 1]; xlabel="Time", ylabel="X", title="The Logistics Equation")

        for (x0, color) in zip(x_inits, TRAJ_COLORS)
            traj, ts = solve_traj(logistic_eq, [Float64(x0)], p, tspan, 1000)
            lines!(ax, ts, traj[1, :]; label="X = $x0", color)
        end
        axislegend(ax; position=:rb)

        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_logistic_equation_plot()
        return fig, Dynamics.save(fig, "logistic-eq")
    end

    _show_result(main())
end

# ╔═╡ 7084aa2e-2d5a-535a-86e7-e7962c2bc84d
md"""
### `ch02_mod_seir.jl`
"""

# ╔═╡ 2786f2c1-8cbb-5124-a64f-3251d4af5fbd
let
    _FIGURE_TMP_READY
    # SEIR 传染病模型：不同传播倍率 ϱ 下的感染曲线
    # 运行（仓库根目录）：julia --project julia/ch02_mod_seir.jl
    # 输出：images/mod-seir.png


    RHOS = (1, 0.6, 0.4)
    CURVE_COLORS = ("#1f77b4", "#ff7f0e", "#2ca02c")

    function create_seir_plot()
        tspan = (0.0, 800.0)
        u0 = [999999.0, 0.0, 1.0, 0.0]  # (S, E, I, R)

        fig = Figure(size=(540, 420))
        ax = Axis(fig[1, 1]; xlabel="Time (days)", ylabel="Number",
            title="Number of Infection by Function of Time")

        for (rho, color) in zip(RHOS, CURVE_COLORS)
            p = (rho=rho, population=1e6, alpha=0.2, beta=0.266, gamma=1 / 14)
            traj, ts = solve_traj(SEIR, u0, p, tspan, 5000)
            lines!(ax, ts, traj[2, :]; label="ϱ = $rho", color)
        end
        axislegend(ax; position=:rt)

        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_seir_plot()
        return fig, Dynamics.save(fig, "mod-seir")
    end

    _show_result(main())
end

# ╔═╡ bb060e16-052d-5ab7-81d8-bda82690817f
md"""
### `ch02_mod_sir.jl`
"""

# ╔═╡ b67826ce-4d32-5d16-a292-03e6b5ddd60d
let
    _FIGURE_TMP_READY
    # SIR 传染病模型：三种初始感染规模下的 S/I/R 时间演化
    # 运行（仓库根目录）：julia --project julia/ch02_mod_sir.jl
    # 输出：images/mod-sir.png


    COMPARTMENTS = (("S", "#1f77b4"), ("I", "#ff7f0e"), ("R", "#2ca02c"))

    function create_sir_plot()
        tspan = (0.0, 50.0)
        inits = ((9999, 1, 0), (9900, 100, 0), (5000, 5000, 0))
        p = (beta=0.7, gamma=0.2, population=10000.0)

        fig = Figure(size=(960, 330))
        axs = [Axis(fig[1, i]; xlabel="Time (days)",
            title="$(init[1]) susceptible and $(init[2]) infected")
               for (i, init) in enumerate(inits)]
        axs[1].ylabel = "Number of People"

        for (ax, init) in zip(axs, inits)
            traj, ts = solve_traj(SIR, Float64.(collect(init)), p, tspan, 5000)
            for (j, (label, color)) in enumerate(COMPARTMENTS)
                lines!(ax, ts, traj[j, :]; label, color)
            end
            axislegend(ax; position=:rt)
        end

        return fig, axs
    end

    function main()
        book_theme!()
        fig, _ = create_sir_plot()
        return fig, Dynamics.save(fig, "mod-sir")
    end

    _show_result(main())
end

# ╔═╡ f973af77-5ea0-5249-beae-7caefbf01c6e
md"""
### `ch02_replicator.jl`
"""

# ╔═╡ b2145908-ba4c-52b7-add3-50c17115c3ce
let
    _FIGURE_TMP_READY
    # 复制子方程：从收益表到向量场
    # 运行（仓库根目录）：julia --project julia/ch02_replicator.jl
    # 输出：终端打印 X(400)；images/replicator-eq.png


    # 收益表：(A,A)=(0,0), (A,B)=(-1,+1), (B,A)=(+1,-1), (B,B)=(-0.5,-0.5)
    # r_A = X - 1, r_B = 1.5X - 0.5
    # dot(X) = (r_A - r_B) X (1 - X) = 0.5 (X + 1) X (X - 1)
    f(X) = 0.5 * (X + 1) * X * (X - 1)

    function rk4(x0, tspan, h)
        t0, t1 = tspan
        n = round(Int, (t1 - t0) / h)
        ts = Float64[t0]
        xs = Float64[x0]
        x = x0
        t = t0
        for _ in 1:n
            k1 = f(x)
            k2 = f(x + h * k1 / 2)
            k3 = f(x + h * k2 / 2)
            k4 = f(x + h * k3)
            x += h * (k1 + 2k2 + 2k3 + k4) / 6
            t += h
            push!(ts, t)
            push!(xs, x)
        end
        return ts, xs
    end

    function create_replicator_plot()
        ts, xs = rk4(0.6, (0.0, 400.0), 0.01)
        println("X0 = 0.6, t = 400 -> X = ", round(xs[end]; digits=5))

        fig = Figure(size=(540, 420))
        ax = Axis(fig[1, 1]; xlabel="Time", ylabel="X", title="Replicator dynamics")
        lines!(ax, ts, xs; color="#1f77b4")
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_replicator_plot()
        return fig, Dynamics.save(fig, "replicator-eq")
    end

    _show_result(main())
end

# ╔═╡ 9e62f2fc-db79-4237-8295-53e6a969b21f
md"""
## 补充小节：种群观测数据

转写自 `pop.ipynb`：四种典型种群时间序列、纽芬兰鳕鱼生物量与猞猁–野兔周期。复现 `images/bif-mode.png`、`pop-cod-stock.png`、`pop-hare-lynx.png`。
"""

# ╔═╡ 4dc404b4-24ca-44d9-9a99-7a23c456f1c2
begin
    # data/ 位于仓库根目录；兼容从仓库根目录、notebooks/course 或 notebooks 启动。
    const _POP_DATA_DIR = let
        candidates = (
            normpath(joinpath(pwd(), "data")),
            normpath(joinpath(pwd(), "..", "..", "data")),
            normpath(joinpath(pwd(), "..", "data")),
        )
        first(d for d in candidates if isfile(joinpath(d, "population.csv")))
    end

    """按表头读取 CSV，返回 `(header, rows)`，单元格均为字符串。"""
    function _read_pop_rows(name)
        lines = strip.(filter(l -> !isempty(strip(l)), readlines(joinpath(_POP_DATA_DIR, name))))
        header = strip.(split(lines[1], ','))
        rows = [strip.(split(line, ',')) for line in lines[2:end]]
        return header, rows
    end
    println("种群数据目录：", _POP_DATA_DIR)
end

# ╔═╡ 2bf76116-04a7-487a-8847-40870a631cf5
md"""
### 种群时间序列（`pop.ipynb`）
"""

# ╔═╡ 01a7595b-c0b4-4688-9521-638f0a4254d5
let
    _FIGURE_TMP_READY
    # 四种典型种群时间序列：稳定平衡、规则振荡、混沌乱跳、突然崩溃
    # 数据：data/population.csv
    # 转写自 pop.ipynb「种群数据」；输出：images/bif-mode.png

    function create_population_modes_plot()
        _, rows = _read_pop_rows("population.csv")
        xs = [parse(Float64, r[1]) for r in rows]
        ys = [parse(Float64, r[2]) for r in rows]
        series = [r[3] for r in rows]
        label_en = Dict("稳定平衡" => "stable equilibrium", "规则振荡" => "regular oscillation",
            "混沌乱跳" => "chaotic jumps", "突然崩溃" => "sudden collapse")
        color_map = Dict(
            "稳定平衡" => "#A3A500",
            "规则振荡" => "#C77CFF",
            "混沌乱跳" => "#F8766D",
            "突然崩溃" => "#00BFC4",
        )

        fig = Figure(size=(500, 400); backgroundcolor=:white)
        ax = Axis(fig[1, 1];
            xlabel=_ZH ? "时间" : "time",
            ylabel=_ZH ? "种群数量" : "population",
            limits=(0.6, 10.4, -4, 84),
            xticks=[2.5, 5.0, 7.5, 10.0], yticks=0:20:80,
            topspinevisible=true, rightspinevisible=true,
            xgridcolor="#dedede", ygridcolor="#dedede")
        # 原图图例按中文名称排序：混沌乱跳、稳定平衡、突然崩溃、规则振荡
        for s in sort(unique(series))
            idx = findall(==(s), series)
            scatterlines!(ax, xs[idx], ys[idx]; color=color_map[s],
                linewidth=1.5, marker=:circle, markersize=6,
                label=_ZH ? s : label_en[s])
        end
        Legend(fig[0, 1], ax, "series"; orientation=:horizontal,
            framevisible=false, nbanks=1, labelsize=9, titleposition=:left)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_population_modes_plot()
        return fig, _save_png(fig, "pop-mode.png")
    end

    _show_result(main())
end

# ╔═╡ 7fb4482b-a3f1-4e65-b748-ac548be2eb87
md"""
### 纽芬兰鳕鱼生物量（`pop.ipynb`）
"""

# ╔═╡ 711235f6-3601-448d-b219-252ccac7668a
let
    _FIGURE_TMP_READY
    # 纽芬兰鳕鱼生物量变化（1960–2000）
    # 数据：data/pop-cod.csv
    # 转写自 pop.ipynb「Cod Stock」；输出：images/pop-cod-stock.png

    function create_cod_stock_plot()
        _, rows = _read_pop_rows("pop-cod.csv")
        year = [parse(Float64, r[1]) for r in rows]
        biomass = [parse(Float64, r[2]) for r in rows]
        # 透明背景：Figure 与 Axis 均不绘制背景色块
        bg = :transparent

        fig = Figure(size=(800, 400); backgroundcolor=bg)
        ax = Axis(fig[1, 1];
            title=_ZH ? "纽芬兰鳕鱼生物量变化（1960 - 2000）" :
                  "Newfoundland cod biomass (1960-2000)",
            backgroundcolor=bg, xgridvisible=false,
            ygridcolor="#d8d2c7", ygridwidth=1.3)

        lines!(ax, year, biomass; color="#0f3323", linewidth=3)
        scatter!(ax, year, biomass; color="#00507a", strokecolor="#0f3323",
            strokewidth=1.2, markersize=8)
        for (x, y) in zip(year, biomass)
            text!(ax, x + 1.05, y; text=@sprintf("%g", y), fontsize=10)
        end
        xlims!(ax, 1958, 2008)
        ylims!(ax, 0, 86)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_cod_stock_plot()
        return fig, _save_png(fig, "pop-cod-stock.png")
    end

    _show_result(main())
end

# ╔═╡ bf9ad670-9dac-4c59-981e-31c4f269cf46
md"""
### 猞猁与野兔周期（`pop.ipynb`）
"""

# ╔═╡ 22385595-e3bf-4297-9206-8dc6d40a05fe
let
    _FIGURE_TMP_READY
    # 猞猁与野兔数量周期（1845–1935）
    # 数据：data/pop-hare.csv
    # 转写自 pop.ipynb「Hare-Lynx」；输出：images/pop-hare-lynx.png

    function create_hare_lynx_plot()
        _, rows = _read_pop_rows("pop-hare.csv")
        year = [parse(Float64, r[1]) for r in rows]
        hare = [parse(Float64, r[2]) for r in rows]
        lynx = [parse(Float64, r[3]) for r in rows]
        # 透明背景：Figure 与 Axis 均不绘制背景色块
        bg = :transparent
        green, dark, blue = "#5d955d", "#173627", "#4c98c8"

        fig = Figure(size=(800, 400); backgroundcolor=bg)
        ax = Axis(fig[1, 1];
            title=_ZH ? "猞猁与野兔数量周期（1845 - 1935）" :
                  "Hare and lynx cycles (1845-1935)",
            backgroundcolor=bg, xgridvisible=false,
            ygridcolor="#d0c7b8", ygridwidth=1.2)

        scatterlines!(ax, year, hare; color=green, linewidth=2.5,
            marker=:circle, markersize=6, markercolor=blue,
            label=_ZH ? "野兔指数" : "hare")
        scatterlines!(ax, year, lynx; color=dark, linewidth=2.5,
            marker=:circle, markersize=6, markercolor=dark,
            label=_ZH ? "猞猁指数" : "lynx")

        for (x, y) in zip(year, hare)
            text!(ax, x + 1.0, y - 2; text=@sprintf("%g", y), color=green,
                fontsize=9, align=(:left, :center))
        end
        for (x, y) in zip(year, lynx)
            text!(ax, x + 1.0, y - 1; text=@sprintf("%g", y), color=dark,
                fontsize=9, align=(:left, :center))
        end
        xlims!(ax, 1841, 1939)
        ylims!(ax, 16, 112)
        axislegend(ax; position=:ct, orientation=:horizontal, framevisible=false,
            labelsize=10)
        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_hare_lynx_plot()
        return fig, _save_png(fig, "pop-hare-lynx.png")
    end

    _show_result(main())
end

# ╔═╡ 12512df9-865a-4c31-bb19-58e14673e8a1
md"""
## 补充小节：分岔课件中的 Lotka–Volterra 相图与种群时间序列

复现 `images/bif-lv.png`（原图由 matplotlib 10×5 in / 100 dpi 生成，透明背景）。
两面板共用系数 \$(a, b, c, d) = (1, 0.7, 0.35, 1)$：左面板为 20×20 方向场（单位箭头、模长 jet 着色、pivot 居中、按坐标轴宽度自动缩放）与 5 条红色闭合轨线，
右面板为初值 \$(10, 5)\$ 的猎物 / 捕食者时间序列。
数值解按原图逐位复刻 scipy `solve_ivp` 的默认 RK45（`rtol=1e-3`、`atol=1e-6`、`t_eval` 1000 点、四次稠密输出），
因此保留自适应步长带来的数值耗散（轨线逐圈内缩、时间序列峰值衰减），与原图一致。
"""

# ╔═╡ 59eb0035-6de9-414c-ae4f-bfba29f8a22e
md"""
### Lotka–Volterra 相图与时间序列
"""

# ╔═╡ b757a28f-7f0b-4a23-a18f-cccefea213f1
let
    _FIGURE_TMP_READY
    # 复现 images/bif-lv.png：左面板方向场 + 5 条轨线（v·(c/d, a/b)，v = 1..5），右面板 (10, 5) 时间序列。
    # 坐标按原图像素布置（透明画布 1000×500），文字、刻度、网格、图例均按原图 matplotlib 默认样式手工重建。

    # ---------- scipy solve_ivp 默认 RK45 的逐位移植：Dormand–Prince 5(4)、简单步长控制、四次稠密输出 ----------
    RK_C = (0.0, 1/5, 3/10, 4/5, 8/9, 1.0)
    RK_A = (
        (1/5,),
        (3/40, 9/40),
        (44/45, -56/15, 32/9),
        (19372/6561, -25360/2187, 64448/6561, -212/729),
        (9017/3168, -355/33, 46732/5247, 49/176, -5103/18656),
    )
    RK_B = (35/384, 0.0, 500/1113, 125/192, -2187/6784, 11/84)
    RK_E = (-71/57600, 0.0, 71/16695, -71/1920, 17253/339200, -22/525, 1/40)
    RK_P = (
        (1.0, -8048581381/2820520608, 8663915743/2820520608, -12715105075/11282082432),
        (0.0, 0.0, 0.0, 0.0),
        (0.0, 131558114200/32700410799, -68118460800/10900136933, 87487479700/32700410799),
        (0.0, -1754552775/470086768, 14199869525/1410260304, -10690763975/1880347072),
        (0.0, 127303824393/49829197408, -318862633887/49829197408, 701980252875/199316789632),
        (0.0, -282668133/205662961, 2019193451/616988883, -1453857185/822651844),
        (0.0, 40617522/29380423, -110615467/29380423, 69997945/29380423),
    )
    _rms(v) = sqrt(sum(abs2, v) / length(v))

    function _rk45_init_step(f, t0, y0, t_bound, f0, rtol, atol)
        interval = abs(t_bound - t0)
        scale = atol .+ abs.(y0) .* rtol
        d0 = _rms(y0 ./ scale)
        d1 = _rms(f0 ./ scale)
        h0 = (d0 < 1e-5 || d1 < 1e-5) ? 1e-6 : 0.01 * d0 / d1
        h0 = min(h0, interval)
        f1 = f(t0 + h0, y0 .+ h0 .* f0)
        d2 = _rms((f1 .- f0) ./ scale) / h0
        h1 = (d1 <= 1e-15 && d2 <= 1e-15) ? max(1e-6, h0 * 1e-3) :
             (0.01 / max(d1, d2))^(1 / 5)
        return min(100 * h0, h1, interval)
    end

    function _rk45_solve(f, tspan, y0; rtol=1e-3, atol=1e-6)
        t, t_bound = float(tspan[1]), float(tspan[2])
        direction = t_bound > t ? 1.0 : -1.0
        y = collect(float.(y0))
        n = length(y)
        K = [zeros(n) for _ in 1:7]
        K[1] .= f(t, y)
        h_abs = _rk45_init_step(f, t, y, t_bound, K[1], rtol, atol)
        seg_t0 = Float64[]
        seg_t1 = Float64[]
        seg_y0 = Vector{Vector{Float64}}()
        seg_Q = Vector{Vector{Float64}}()
        while true
            min_step = 10 * abs(nextfloat(t) - t)
            step_rejected = false
            local t_new, y_new
            while true
                h_abs < min_step && error("required step size is less than spacing between numbers")
                h = h_abs * direction
                t_new = t + h
                if direction * (t_new - t_bound) > 0
                    t_new = t_bound
                end
                h = t_new - t
                h_abs = abs(h)
                for s in 1:5
                    a = RK_A[s]
                    dy = zeros(n)
                    for j in 1:s
                        a[j] == 0 && continue
                        @. dy += K[j] * a[j]
                    end
                    @. dy *= h
                    K[s+1] .= f(t + RK_C[s+1] * h, y .+ dy)
                end
                y_new = copy(y)
                for j in 1:6
                    RK_B[j] == 0 && continue
                    @. y_new += K[j] * (h * RK_B[j])
                end
                K[7] .= f(t + h, y_new)
                scale = atol .+ max.(abs.(y), abs.(y_new)) .* rtol
                err = zeros(n)
                for j in 1:7
                    RK_E[j] == 0 && continue
                    @. err += K[j] * (RK_E[j] * h)
                end
                error_norm = _rms(err ./ scale)
                if error_norm < 1
                    factor = error_norm == 0 ? 10.0 :
                             min(10.0, 0.9 * error_norm^(-0.2))
                    step_rejected && (factor = min(1.0, factor))
                    h_abs *= factor
                    break
                else
                    h_abs *= max(0.2, 0.9 * error_norm^(-0.2))
                    step_rejected = true
                end
            end
            Q = zeros(n * 4)
            for i in 1:n, j in 1:4
                s = 0.0
                for r in 1:7
                    RK_P[r][j] == 0 && continue
                    s += K[r][i] * RK_P[r][j]
                end
                Q[(i-1)*4+j] = s
            end
            push!(seg_t0, t)
            push!(seg_t1, t_new)
            push!(seg_y0, copy(y))
            push!(seg_Q, Q)
            t = t_new
            y = y_new
            K[1] .= K[7]
            t == t_bound && break
        end
        return seg_t0, seg_t1, seg_y0, seg_Q
    end

    function _rk45_dense(tq, seg_t0, seg_t1, seg_y0, seg_Q)
        uniq = vcat(seg_t0[1], seg_t1)
        n = length(seg_y0[1])
        out = Matrix{Float64}(undef, n, length(tq))
        for (k, t) in enumerate(tq)
            seg = clamp(searchsortedlast(uniq, t), 1, length(seg_t0))
            t0, t1 = seg_t0[seg], seg_t1[seg]
            h = t1 - t0
            x = (t - t0) / h
            p = (x, x^2, x^3, x^4)
            y0 = seg_y0[seg]
            Q = seg_Q[seg]
            for i in 1:n
                s = 0.0
                for j in 1:4
                    s += Q[(i-1)*4+j] * p[j]
                end
                out[i, k] = y0[i] + h * s
            end
        end
        return out
    end

    function _solve_lv(u0; a=1.0, b=0.7, c=0.35, d=1.0)
        f(t, u) = [a*u[1] - b*u[1]*u[2], -c*u[2] + d*u[1]*u[2]]
        s0, s1, sy, sQ = _rk45_solve(f, (0.0, 100.0), collect(float.(u0)))
        return _rk45_dense(collect(range(0.0, 100.0; length=1000)), s0, s1, sy, sQ)
    end

    # ---------- matplotlib jet 颜色映射（分段线性插值） ----------
    function _pw_col(x, ctrl)
        x = clamp(x, 0.0, 1.0)
        for k in 1:(length(ctrl)-1)
            x0, y0 = ctrl[k]
            x1, y1 = ctrl[k+1]
            if x <= x1
                return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            end
        end
        return ctrl[end][2]
    end

    function _jet(x)
        r = _pw_col(x, ((0.0, 0.0), (0.35, 0.0), (0.66, 1.0), (0.89, 1.0), (1.0, 0.5)))
        g = _pw_col(x, ((0.0, 0.0), (0.125, 0.0), (0.375, 1.0), (0.64, 1.0), (0.91, 0.0), (1.0, 0.0)))
        b = _pw_col(x, ((0.0, 0.5), (0.11, 1.0), (0.34, 1.0), (0.65, 0.0), (1.0, 0.0)))
        return RGBf(r, g, b)
    end

    # ---------- 矩形裁剪（Sutherland–Hodgman） ----------
    function _clip_edge(poly, inside, inter)
        out = Point2f[]
        isempty(poly) && return out
        prev = poly[end]
        pin = inside(prev)
        for cur in poly
            cin = inside(cur)
            if cin
                pin || push!(out, inter(prev, cur))
                push!(out, cur)
            elseif pin
                push!(out, inter(prev, cur))
            end
            prev = cur
            pin = cin
        end
        return out
    end

    function _clip_rect(poly, xmin, xmax, ymin, ymax)
        p = poly
        p = _clip_edge(p, q -> q[1] >= xmin, (a, b) -> (t=(xmin - a[1]) / (b[1] - a[1]); Point2f(xmin, a[2] + t * (b[2] - a[2]))))
        p = _clip_edge(p, q -> q[1] <= xmax, (a, b) -> (t=(xmax - a[1]) / (b[1] - a[1]); Point2f(xmax, a[2] + t * (b[2] - a[2]))))
        p = _clip_edge(p, q -> q[2] >= ymin, (a, b) -> (t=(ymin - a[2]) / (b[2] - a[2]); Point2f(a[1] + t * (b[1] - a[1]), ymin)))
        p = _clip_edge(p, q -> q[2] <= ymax, (a, b) -> (t=(ymax - a[2]) / (b[2] - a[2]); Point2f(a[1] + t * (b[1] - a[1]), ymax)))
        return p
    end



    LV_A, LV_B, LV_C, LV_D = 1.0, 0.7, 0.35, 1.0
    LV_W, LV_H = 1000, 500

    # 版面几何（像素坐标，左上角为原点，y 向下）
    L_X0, L_X1, L_Y0, L_Y1 = 51.0, 480.0, 10.0, 453.0   # left panel bbox
    R_X0, R_X1 = 554.0, 983.0                           # right panel bbox (rows same)
    _lpx(x) = L_X0 + (L_X1 - L_X0) / 5.0 * x
    _lpy(y) = L_Y1 - (L_Y1 - L_Y0) / 10.0 * y
    _rpx(t) = R_X0 + (R_X1 - R_X0) / 100.0 * t


    function create_bif_lv_plot()
        fig = Figure(size=(LV_W, LV_H); backgroundcolor=:transparent, figure_padding=0)
        ax = Axis(fig[1, 1]; backgroundcolor=:transparent,
            limits=(0, LV_W, 0, LV_H), aspect=DataAspect(),
            xgridvisible=false, ygridvisible=false,
            xticksvisible=false, yticksvisible=false,
            xticklabelsvisible=false, yticklabelsvisible=false,
            xlabelvisible=false, ylabelvisible=false,
            leftspinevisible=false, rightspinevisible=false,
            topspinevisible=false, bottomspinevisible=false)
        ax.xminorticksvisible[] = false
        ax.yminorticksvisible[] = false
        # 像素坐标（y 向下）→ 绘图坐标（y 向上）
        P(x, y) = Point2f(x, LV_H - y)

        # ---------------- 数值解 ----------------
        t_eval = collect(range(0.0, 100.0; length=1000))
        x_eq, y_eq = LV_C / LV_D, LV_A / LV_B
        orbits = [_solve_lv([v * x_eq, v * y_eq]) for v in 1:5]
        ts_sol = _solve_lv([10.0, 5.0])
        # 右面板纵轴范围：对两条曲线取 matplotlib 自动缩放（上下各留 5% 边距）
        ylo_d = min(minimum(ts_sol[1, :]), minimum(ts_sol[2, :]))
        yhi_d = max(maximum(ts_sol[1, :]), maximum(ts_sol[2, :]))
        pad = 0.05 * (yhi_d - ylo_d)
        ylo, yhi = ylo_d - pad, yhi_d + pad
        _rpy(v) = L_Y1 - (L_Y1 - L_Y0) * (v - ylo) / (yhi - ylo)

        # ---------------- 网格（曲线之下，按原图像素中心对齐） ----------------
        GRID = RGBf(176/255, 176/255, 176/255)
        glw = 0.8 * 100 / 72
        gridsegs = Point2f[]
        for c in (137.5, 223.5, 308.5, 394.5)
            push!(gridsegs, P(c, L_Y0), P(c, L_Y1))
        end
        for r in (364.5, 275.5, 187.5, 98.5)
            push!(gridsegs, P(L_X0, r), P(L_X1, r))
        end
        for c in (640.5, 726.5, 811.5, 897.5)
            push!(gridsegs, P(c, L_Y0), P(c, L_Y1))
        end
        for r in (379.5, 326.5, 273.5, 220.5, 167.5, 114.5, 61.5)
            push!(gridsegs, P(R_X0, r), P(R_X1, r))
        end
        linesegments!(ax, gridsegs; color=GRID, linewidth=glw)

        # ---------------- 方向场箭头（matplotlib quiver 几何：单位方向、模长着色、pivot 居中） ----------------
        gx = collect(range(0.0, 5.0; length=20))
        gy = collect(range(0.0, 10.0; length=20))
        qpts = collect(Iterators.product(gy, gx))   # 与 meshgrid 相同的逐行 (y, x) 顺序
        X = [q[2] for q in qpts]
        Y = [q[1] for q in qpts]
        U = [LV_A*x - LV_B*x*y for (x, y) in zip(X, Y)]
        V = [-LV_C*y + LV_D*x*y for (x, y) in zip(X, Y)]
        M = hypot.(U, V)
        Mm = copy(M)
        Mm[Mm .== 0] .= 1.0
        Un, Vn = U ./ Mm, V ./ Mm
        N = length(X)
        sn = clamp(sqrt(N), 8.0, 25.0)
        width = 0.06 * 1.0 / sn          # 坐标轴宽度记作 1 个宽度单位
        amean = sum(abs.(complex.(Un, Vn))) / N
        scale = 1.8 * amean * sn / 1.0
        mmin, mmax = minimum(M), maximum(M)
        xq = [0.0, -4.5, -5.0, 0.0]
        yq = 0.5 .* [1.0, 1.0, 3.0, 0.0]
        ii = [1, 2, 3, 4, 3, 2, 1, 1]
        minsh = 1.0 * 5.0
        verts = Point2f[]
        faces = CairoMakie.GeometryBasics.TriangleFace{Int}[]
        vcols = RGBf[]
        function _emit!(poly, col)
            length(poly) < 3 && return
            base = length(verts)
            append!(verts, poly)
            append!(vcols, fill(col, length(poly)))
            for i in 2:(length(poly)-1)
                push!(faces, CairoMakie.GeometryBasics.TriangleFace{Int}(base + 1, base + i, base + i + 1))
            end
        end
        clipx0, clipx1, clipy0, clipy1 = L_X0, L_X1, L_Y0, L_Y1
        for k in 1:N
            a = abs(complex(Un[k], Vn[k]))
            L = a * (1.0 / (scale * width))
            if L < 1.0
                th = (0:7) .* (pi / 3.0)
                xv = cos.(th) .* 0.5
                yv = sin.(th) .* 0.5
            else
                xv = xq .+ [0.0, 1.0, 1.0, 1.0] .* L
                yv = copy(yq)
                xv = xv[ii]
                yv = yv[ii]
                yv[4:7] .*= -1
                xv .-= 0.5 * xv[4]
            end
            theta = atan(Vn[k], Un[k])
            ct, st = cos(theta), sin(theta)
            dxx = (xv .* ct .- yv .* st) .* width
            dyy = (xv .* st .+ yv .* ct) .* width
            px = _lpx(X[k]) .+ 429.0 .* dxx
            py = _lpy(Y[k]) .- 429.0 .* dyy
            poly = Point2f[P(px[j], py[j]) for j in 1:length(px)]
            _emit!(_clip_rect(poly, clipx0, clipx1, LV_H - clipy1, LV_H - clipy0),
                _jet((M[k] - mmin) / (mmax - mmin)))
        end
        mesh!(ax, verts, faces; color=vcols, shading=false)

        # ---------------- 轨线与时间序列 ----------------
        for orb in orbits
            lines!(ax, [_lpx(orb[1, k]) for k in 1:size(orb, 2)], [LV_H - _lpy(orb[2, k]) for k in 1:size(orb, 2)]
                ; color=RGBf(1, 0, 0), linewidth=1.5 * 100 / 72, joinstyle=:round, linecap=:square)
        end
        lines!(ax, _rpx.(t_eval), [LV_H - _rpy(v) for v in ts_sol[1, :]]
            ; color=RGBf(31/255, 119/255, 180/255), linewidth=1.5 * 100 / 72)
        lines!(ax, _rpx.(t_eval), [LV_H - _rpy(v) for v in ts_sol[2, :]]
            ; color=RGBf(255/255, 127/255, 14/255), linewidth=1.5 * 100 / 72)

        # ---------------- 边框与刻度 ----------------
        fsegs = Point2f[]
        for p in ((L_X0 + 0.5, L_Y0 + 0.5), (L_X1 + 0.5, L_Y0 + 0.5), (L_X1 + 0.5, L_Y1 + 0.5), (L_X0 + 0.5, L_Y1 + 0.5))
            push!(fsegs, P(p[1], p[2]))
        end
        for p in ((R_X0 + 0.5, L_Y0 + 0.5), (R_X1 + 0.5, L_Y0 + 0.5), (R_X1 + 0.5, L_Y1 + 0.5), (R_X0 + 0.5, L_Y1 + 0.5))
            push!(fsegs, P(p[1], p[2]))
        end
        BLK = RGBf(0, 0, 0)
        linesegments!(ax, fsegs; color=BLK, linewidth=0.8 * 100 / 72)

        ticklen = 3.5 * 100 / 72
        tsegs = Point2f[]
        for c in (51.5, 137.5, 223.5, 308.5, 394.5, 480.5)
            push!(tsegs, P(c, 453.5), P(c, 453.5 + ticklen))
        end
        for c in (554.5, 640.5, 726.5, 811.5, 897.5, 983.5)
            push!(tsegs, P(c, 453.5), P(c, 453.5 + ticklen))
        end
        for r in (453.5, 364.5, 275.5, 187.5, 98.5, 10.5)
            push!(tsegs, P(51.5, r), P(51.5 - ticklen, r))
        end
        for r in (432.5, 379.5, 326.5, 273.5, 220.5, 167.5, 114.5, 61.5)
            push!(tsegs, P(554.5, r), P(554.5 - ticklen, r))
        end
        linesegments!(ax, tsegs; color=BLK, linewidth=0.8 * 100 / 72)

        # ---------------- 文字 ----------------
        FS = 10 * 100 / 72
        txt(x, y, s; halign=:center, valign=:center, rot=0.0, fs=FS) =
            text!(ax, P(x, y); text=s, align=(halign, valign), rotation=rot,
                fontsize=fs, color=BLK)
        # tick labels
        for (k, s) in enumerate(("0", "1", "2", "3", "4", "5"))
            txt(_lpx(k - 1), 453.5 + ticklen + 1.5, s; halign=:center, valign=:top)
        end
        for (k, s) in enumerate(("0", "20", "40", "60", "80", "100"))
            txt(_rpx(20 * (k - 1)), 453.5 + ticklen + 1.5, s; halign=:center, valign=:top)
        end
        for (k, s) in enumerate(("0", "2", "4", "6", "8", "10"))
            txt(51.5 - ticklen - 5.0, _lpy(2 * (k - 1)) + 0.75, s; halign=:right, valign=:center)
        end
        for (k, s) in enumerate(("0.0", "2.5", "5.0", "7.5", "10.0", "12.5", "15.0", "17.5"))
            txt(554.5 - ticklen - 5.0, _rpy(2.5 * (k - 1)) + 0.75, s; halign=:right, valign=:center)
        end
        # axis labels
        txt((L_X0 + L_X1) / 2, 488.0, "Number of Preys"; halign=:center, valign=:center)
        txt(9.5, (L_Y0 + L_Y1) / 2 + 0.5, "Number of Predators"; halign=:center, valign=:center, rot=pi / 2)
        txt((R_X0 + R_X1) / 2, 488.0, "Time"; halign=:center, valign=:center)
        txt(500.0, (L_Y0 + L_Y1) / 2 + 2.5, "Population"; halign=:center, valign=:center, rot=pi / 2)

        # ---------------- 图例 ----------------
        function _rrect(x0, y0, x1, y1, r)
            pts = Point2f[]
            for (cx, cy, a0) in ((x1 - r, y0 + r, -pi/2), (x1 - r, y1 - r, 0.0),
                (x0 + r, y1 - r, pi/2), (x0 + r, y0 + r, pi))
                for t in 0:8
                    a = a0 + (pi/2) * t / 8
                    push!(pts, P(cx + r * cos(a), cy + r * sin(a)))
                end
            end
            return pts
        end
        LEG_FACE = RGBAf(1, 1, 1, 0.8)
        LEG_EDGE = RGBAf(204/255, 204/255, 204/255, 0.8)
        # left legend
        poly!(ax, _rrect(355.5, 17.5, 473.5, 126.5, 3.0); color=LEG_FACE, strokecolor=LEG_EDGE, strokewidth=0.8 * 100 / 72)
        # right legend
        poly!(ax, _rrect(859.5, 17.5, 976.5, 63.5, 3.0); color=LEG_FACE, strokecolor=LEG_EDGE, strokewidth=0.8 * 100 / 72)
        labels = ["X0=(0, 1)", "X0=(1, 3)", "X0=(1, 4)", "X0=(1, 6)", "X0=(2, 7)"]
        for k in 1:5
            yc = 28.0 + 21.0 * (k - 1)
            lines!(ax, [P(361.0, yc), P(388.0, yc)]; color=RGBf(1, 0, 0), linewidth=1.5 * 100 / 72,
                linecap=:square)
            txt(400.1, yc + 0.5, labels[k]; halign=:left, valign=:center)
        end
        lines!(ax, [P(865.0, 28.0), P(892.0, 28.0)]; color=RGBf(31/255, 119/255, 180/255),
            linewidth=1.5 * 100 / 72, linecap=:square)
        txt(904.1, 28.5, "Preys"; halign=:left, valign=:center)
        lines!(ax, [P(865.0, 49.0), P(892.0, 49.0)]; color=RGBf(255/255, 127/255, 14/255),
            linewidth=1.5 * 100 / 72, linecap=:square)
        txt(904.1, 49.5, "Predators"; halign=:left, valign=:center)

        return fig, ax
    end

    function main()
        book_theme!()
        fig, _ = create_bif_lv_plot()
        return fig, _save_png(fig, "bif-lv.png")
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ f40adb41-d2ca-50c9-a3f1-11a215dcb872
# ╔═╡ f4ed2082-5d28-5500-8f79-b408004aacf9
# ╔═╡ c09ee0f4-58c9-5d4f-9398-0ccaa46df56c
# ╔═╡ 5f1ebcae-1be7-510a-bbad-b9a08fda8f05
# ╔═╡ 02279588-6e6e-53fd-bca2-4f83e1f107c9
# ╔═╡ cca60b86-3a9a-5cee-9894-77d37d15fc0e
# ╔═╡ ab015160-3423-5118-9111-465c58efde98
# ╔═╡ 2d2d6968-16f2-55e5-8d1e-d9b4864304be
# ╔═╡ da198423-2c9b-59e1-9317-3fae85fd5e68
# ╔═╡ a0025c62-9ddd-5a61-b8dd-e726a1f7c2ea
# ╔═╡ 7084aa2e-2d5a-535a-86e7-e7962c2bc84d
# ╔═╡ 2786f2c1-8cbb-5124-a64f-3251d4af5fbd
# ╔═╡ bb060e16-052d-5ab7-81d8-bda82690817f
# ╔═╡ b67826ce-4d32-5d16-a292-03e6b5ddd60d
# ╔═╡ f973af77-5ea0-5249-beae-7caefbf01c6e
# ╔═╡ b2145908-ba4c-52b7-add3-50c17115c3ce
# ╔═╡ 9e62f2fc-db79-4237-8295-53e6a969b21f
# ╔═╡ 4dc404b4-24ca-44d9-9a99-7a23c456f1c2
# ╔═╡ 2bf76116-04a7-487a-8847-40870a631cf5
# ╔═╡ 01a7595b-c0b4-4688-9521-638f0a4254d5
# ╔═╡ 7fb4482b-a3f1-4e65-b748-ac548be2eb87
# ╔═╡ 711235f6-3601-448d-b219-252ccac7668a
# ╔═╡ bf9ad670-9dac-4c59-981e-31c4f269cf46
# ╔═╡ 22385595-e3bf-4297-9206-8dc6d40a05fe
# ╔═╡ 12512df9-865a-4c31-bb19-58e14673e8a1
# ╔═╡ 59eb0035-6de9-414c-ae4f-bfba29f8a22e
# ╔═╡ b757a28f-7f0b-4a23-a18f-cccefea213f1
