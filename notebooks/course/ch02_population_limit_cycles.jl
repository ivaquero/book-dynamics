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

代码来源：`julia/ch02/ch02_*.jl`（共 10 个脚本）。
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
    # 运行（仓库根目录）：julia --project julia/ch02/ch02_growth_rate.jl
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
    # 运行（仓库根目录）：julia --project julia/ch02/ch02_holling_tanner.jl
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
    # 运行（仓库根目录）：julia --project julia/ch02/ch02_logistic_eq.jl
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
    # 运行（仓库根目录）：julia --project julia/ch02/ch02_mod_seir.jl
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
    # 运行（仓库根目录）：julia --project julia/ch02/ch02_mod_sir.jl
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
    # 运行（仓库根目录）：julia --project julia/ch02/ch02_replicator.jl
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

源码与出图脚本：`julia/ch02/ch02_pop_mode.jl`（输出 `images/pop-mode.png`）。
"""

# ╔═╡ 7fb4482b-a3f1-4e65-b748-ac548be2eb87
md"""
### 纽芬兰鳕鱼生物量（`pop.ipynb`）

源码与出图脚本：`julia/ch02/ch02_pop_cod_stock.jl`（输出 `images/pop-cod-stock.png`）。
"""

# ╔═╡ bf9ad670-9dac-4c59-981e-31c4f269cf46
md"""
### 猞猁与野兔周期（`pop.ipynb`）

源码与出图脚本：`julia/ch02/ch02_pop_hare_lynx.jl`（输出 `images/pop-hare-lynx.png`）。
"""

# ╔═╡ 12512df9-865a-4c31-bb19-58e14673e8a1
md"""
## 补充小节：分岔课件中的 Lotka–Volterra 相图与种群时间序列

两面板共用系数 \$(a, b, c, d) = (1, 0.7, 0.35, 1)$：左面板为 20×20 方向场（单位箭头、模长 jet 着色、pivot 居中、按坐标轴宽度自动缩放）与 5 条红色闭合轨线，右面板为初值 \$(10, 5)\$ 的猎物 / 捕食者时间序列。
"""

# ╔═╡ 59eb0035-6de9-414c-ae4f-bfba29f8a22e
md"""
### Lotka–Volterra 相图与时间序列

源码与出图脚本：`julia/ch02/ch02_bif_lv.jl`（输出 `images/bif-lv.png`）。
"""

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
# ╔═╡ 7fb4482b-a3f1-4e65-b748-ac548be2eb87
# ╔═╡ bf9ad670-9dac-4c59-981e-31c4f269cf46
# ╔═╡ 12512df9-865a-4c31-bb19-58e14673e8a1
# ╔═╡ 59eb0035-6de9-414c-ae4f-bfba29f8a22e
