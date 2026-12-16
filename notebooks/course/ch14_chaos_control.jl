### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 14
#> section = 1
#> order = 14
#> title = "第 14 章 混沌控制"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ 62da0343-ea25-52e8-989a-bfa76be946f0
md"""
# 第 14 章 混沌控制

对应 Typst 源文件：`14-混沌控制.typ`。

代码来源：`julia/ch14/ch14_*.jl`（共 3 个脚本）。
"""

# ╔═╡ ce9789b8-6b99-5d09-9309-4687ed9babdb
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 5a24e6ed-7307-550e-a402-628bb239dc78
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

# ╔═╡ 1dbd08e2-db34-5bf8-a106-c541bcb3a27f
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

# ╔═╡ 20f208df-5c90-511f-9f18-1c884b45b382
md"""
### `ch14_ogy_logistic.jl`
"""

# ╔═╡ 55c9cf16-a82f-51ee-981d-56ffa9038a2f
let
    _FIGURE_TMP_READY
    # 第 14 章：OGY 参数微扰控制 Logistic 映射（等待捕获）
    # 运行（仓库根目录）：julia --project julia/ch14/ch14_ogy_logistic.jl
    # 输出：images/ogy-logistic.png


    R_NOMINAL = 3.8
    X_FIXED = 1 - 1 / R_NOMINAL
    LAMBDA_U = R_NOMINAL * (1 - 2 * X_FIXED)
    B_LIN = X_FIXED * (1 - X_FIXED)
    N_FREE = 150
    N_CTRL = 500
    DR_MAX = 0.05
    X0 = 0.6095824194223853

    function run(x0, n_free, n_ctrl, dr_max)
        n_total = n_free + n_ctrl
        x = zeros(n_total)
        dr = zeros(n_total)
        captured = nothing
        x[1] = x0
        for n in 2:n_total
            if n > n_free
                ideal = -LAMBDA_U * (x[n-1] - X_FIXED) / B_LIN
                if abs(ideal) <= dr_max
                    dr[n] = ideal
                    captured === nothing && (captured = n)
                end
            end
            x[n] = logistic_map(x[n-1], R_NOMINAL + dr[n])
        end
        return x, dr, captured
    end

    function main()
        book_theme!()
        x, dr, captured = run(X0, N_FREE, N_CTRL, DR_MAX)
        # Julia 的 1-based 步号比 python 的 0-based 大 1，正文沿用 python 的编号。
        reported = captured === nothing ? "-" : string(captured - 1)
        @printf("不动点 x_F = %.4f, lambda_u = %.3f, 第 %s 步捕获\n",
            X_FIXED, LAMBDA_U, reported)

        fig = Figure(size=(620, 400))
        ax_x = Axis(fig[1, 1]; ylabel="x_n", limits=(nothing, nothing, 0, 1.05))
        lines!(ax_x, x; color=:black, linewidth=0.9)
        hlines!(ax_x, X_FIXED; color="#d7301f", linestyle=:dash, linewidth=1.0, label="x_F")
        vlines!(ax_x, N_FREE; color="#1f77b4", linestyle=:dot, linewidth=1.2)
        text!(ax_x, N_FREE + 8, 0.98; text="control on", color="#1f77b4", fontsize=8,
            align=(:left, :top))
        axislegend(ax_x; position=:rb)

        ax_p = Axis(fig[2, 1]; xlabel="n", ylabel="δr", limits=(nothing, nothing, -1.15 * DR_MAX, 1.15 * DR_MAX))
        lines!(ax_p, dr; color="#1f77b4", linewidth=1.0)
        hlines!(ax_p, DR_MAX; color=:gray, linestyle=:dash, linewidth=0.8)
        hlines!(ax_p, -DR_MAX; color=:gray, linestyle=:dash, linewidth=0.8)
        vlines!(ax_p, N_FREE; color="#1f77b4", linestyle=:dot, linewidth=1.2)

        fig, Dynamics.save(fig, "ogy-logistic")
    end

    _show_result(main())
end

# ╔═╡ 33bc9e3b-81bb-55f3-9d49-b594d61062b1
md"""
### `ch14_pyragas_lorenz.jl`
"""

# ╔═╡ 9c61f60c-442f-5786-b133-91c26d9dfa30
let
    _FIGURE_TMP_READY
    # 第 14 章：Pyragas 时滞反馈控制 Lorenz 不稳平衡点
    # 运行（仓库根目录）：julia --project julia/ch14/ch14_pyragas_lorenz.jl
    # 输出：images/pyragas-lorenz.png，并打印表 14 前的增益扫描


    SIGMA = 10.0
    RHO = 28.0
    BETA = 8.0 / 3.0
    P = (sigma=SIGMA, beta=BETA, rho=RHO)
    TARGET = [sqrt(BETA * (RHO - 1)), sqrt(BETA * (RHO - 1)), RHO - 1]
    DT = 0.005
    TAU = 0.5
    T_SWITCH = 40.0
    T_TOTAL = 80.0
    T_TABLE = 200.0
    GAINS = (1.0, 2.0, 4.0, 8.0, 12.0, 20.0)
    X0 = [1.0, 1.0, 1.0]

    """反馈 u 在一步内视为常量，逐阶段加到 RK4 的右端（与 python rk4 一致）。"""
    function rk4(s, u, dt)
        k1 = lorenz(s, P, 0.0) .+ u
        k2 = lorenz(s .+ 0.5dt .* k1, P, 0.0) .+ u
        k3 = lorenz(s .+ 0.5dt .* k2, P, 0.0) .+ u
        k4 = lorenz(s .+ dt .* k3, P, 0.0) .+ u
        return s .+ dt / 6 .* (k1 .+ 2k2 .+ 2k3 .+ k4)
    end

    function integrate(t_total, dt, tau, gain, t_switch, x0)
        n_steps = round(Int, t_total / dt)
        n_tau = round(Int, tau / dt)
        traj = Matrix{Float64}(undef, 3, n_steps)
        traj[:, 1] = x0
        for i in 2:n_steps
            u = zeros(3)
            if i * dt >= t_switch
                u = gain .* (traj[:, max(i - n_tau, 1)] .- traj[:, i-1])
            end
            traj[:, i] = rk4(traj[:, i-1], u, dt)
        end
        return (0:(n_steps-1)) .* dt, traj
    end

    function errors(traj)
        return [norm(traj[:, i] .- TARGET) for i in axes(traj, 2)]
    end

    function gain_table()
        @printf("tau = %.1f, 目标 C_+ = [%.3f, %.3f, %.3f]\n", TAU, TARGET...)
        for gain in GAINS
            _, traj = integrate(T_TABLE, DT, TAU, gain, T_SWITCH, X0)
            err = errors(traj)[end]
            @printf("K = %5.1f  |x(T) - x*| = %.2e\n", gain, err)
        end
    end

    function main()
        book_theme!()
        t, small = integrate(T_TOTAL, DT, TAU, 2.0, T_SWITCH, X0)
        _, large = integrate(T_TOTAL, DT, TAU, 12.0, T_SWITCH, X0)
        e_small = errors(small)
        e_large = errors(large)

        fig = Figure(size=(620, 440))
        ax_t = Axis(fig[1, 1]; ylabel="x(t)", limits=(nothing, nothing, -12, 22))
        lines!(ax_t, t, small[1, :]; color=:black, linewidth=0.8)
        hlines!(ax_t, TARGET[1]; color="#d7301f", linestyle=:dash, linewidth=1.0,
            label="x*_C+")
        vlines!(ax_t, T_SWITCH; color="#1f77b4", linestyle=:dot, linewidth=1.2)
        text!(ax_t, T_SWITCH + 2, 0.92 * 34 - 12; text="control on, K = 2",
            color="#1f77b4", fontsize=8)
        axislegend(ax_t; position=:rt)

        ax_e = Axis(fig[2, 1]; xlabel="t", ylabel="|x - x*|", yscale=log10)
        lines!(ax_e, t, max.(e_small, 1e-6); color="#1f77b4", linewidth=1.0, label="K = 2")
        lines!(ax_e, t, max.(e_large, 1e-6); color="#ff7f0e", linewidth=1.0, label="K = 12")
        vlines!(ax_e, T_SWITCH; color=:black, linestyle=:dot, linewidth=1.0)
        axislegend(ax_e; position=:lb)

        path = Dynamics.save(fig, "pyragas-lorenz")
        gain_table()
        return fig, path
    end

    _show_result(main())
end

# ╔═╡ dd506291-8f07-5e6a-8a27-d538a43f7137
md"""
### `ch14_pyragas_mackey_glass.jl`
"""

# ╔═╡ f0eff32a-da42-530e-ba3d-ad417db92e81
let
    _FIGURE_TMP_READY
    # 第 14 章：时滞反馈抑制 Mackey–Glass 振荡（打印表 14.1）
    # 运行（仓库根目录）：julia --project julia/ch14/ch14_pyragas_mackey_glass.jl
    # 输出：images/pyragas-mackey-glass.png
    # 延迟语义：受控方程中的延迟严格取正文的 τ = 2（旧版逐字复刻 python 索引，
    # 有效延迟实为 2τ，已修正）；历史函数覆盖 [−(τ+τ_fb), 0]，使 x(t−τ_fb) 在 t ≥ 0 全程有定义。


    L = 6.0
    VMAX = 16.0
    NN = 9
    TAU = 2.0
    TAU_FB = 2.14
    GAINS = (1.0, 2.0, 4.0, 8.0, 16.0)
    T_END = 300.0
    DT = 5e-4
    TAIL = 0.9

    """16·x¹⁰ − 6·x⁹ − 6 = 0 的唯一正实根（正文式 V_max·X^(n+1) − L·X^n − L = 0 在 n = 9 时的定态方程）。"""
    function equilibrium()
        f(x) = VMAX * x^(NN + 1) - L * x^NN - L
        lo, hi = 0.0, 2.0
        for _ in 1:200
            mid = (lo + hi) / 2
            f(mid) > 0 ? (hi = mid) : (lo = mid)
        end
        return (lo + hi) / 2
    end

    # 历史函数：与旧版同形——在 [−τ, 0] 上为 x0 + 0.2·sin 的 4 个完整振荡周期，更早时刻沿用该表达式。
    history(t, x0) = x0 + 0.2 * sin(8π * (t + TAU) / TAU)

    function integrate(gain, tau_fb; t_end=T_END, dt=DT, x0=1.0)
        lag = round(Int, TAU / dt)
        fl = iszero(tau_fb) ? 0 : round(Int, tau_fb / dt)
        pre = lag + fl                       # 前置历史样本数，覆盖 [−(τ+τ_fb), 0]
        steps = Int(t_end / dt)

        xv = Vector{Float64}(undef, pre + steps + 1)
        for k in 0:pre
            xv[k+1] = history((k - pre) * dt, x0)
        end
        # 下标映射：xv[pre + i + 1] 存放 x(t_i)，t_i = i·dt；延迟值直接按 −lag / −fl 取。
        for i in 1:steps
            cur = pre + i
            z = xv[cur-lag]^NN
            dx = L - VMAX * z / (1 + z) * xv[cur]
            if !iszero(fl)
                dx += gain * (xv[cur-fl] - xv[cur])
            end
            xv[cur+1] = xv[cur] + dt * dx
        end
        return collect(0:steps) .* dt, xv[(pre+1):(pre+steps+1)]
    end

    function tail_amplitude(series; frac=TAIL)
        tail = series[(floor(Int, length(series)*frac)+1):end]
        return maximum(tail) - minimum(tail)
    end

    function gain_table()
        free = tail_amplitude(integrate(0.0, 0.0)[2])
        @printf("未受控（K = 0）残余振幅 = %.3f\n", free)
        for gain in GAINS
            amp = tail_amplitude(integrate(gain, TAU_FB)[2])
            @printf("K = %5.2f：残余振幅 = %.3f（降为 %.1f%%）\n", gain, amp, amp / free * 100)
        end
    end

    function main()
        book_theme!()
        xstar = equilibrium()
        fig = Figure(size=(560, 440))
        ax_free = Axis(fig[1, 1]; xlabel="t", ylabel="X(t)", limits=(100, T_END, 0, 26))
        ax_ctrl = Axis(fig[2, 1]; xlabel="t", ylabel="X(t)", limits=(100, T_END, 0, 26))
        for (ax, gain, label) in ((ax_free, 0.0, "K = 0"), (ax_ctrl, 8.0, "K = 8"))
            t, x = integrate(gain, iszero(gain) ? 0.0 : TAU_FB)
            @printf("受控对照（%s）末段范围：[%.3f, %.3f]\n", label, minimum(x), maximum(x))
            # 60 万点直接入图会让 SVG 膨胀到数 MB；每 100 点抽样足够显示弛豫振荡。
            stride = 100
            lines!(ax, t[1:stride:end], x[1:stride:end]; linewidth=0.9)
            hlines!(ax, xstar; color=:gray, linestyle=:dash, linewidth=0.8)
            text!(ax, 104.0, 23.92; text=label, fontsize=9)
        end
        ax_free.title = "Pyragas on Mackey-Glass (X* ≈ $(round(xstar; digits=3)))"

        path = Dynamics.save(fig, "pyragas-mackey-glass")
        println("X* = $(@sprintf("%.16g", xstar))")
        gain_table()
        return fig, path
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ 62da0343-ea25-52e8-989a-bfa76be946f0
# ╔═╡ ce9789b8-6b99-5d09-9309-4687ed9babdb
# ╔═╡ 5a24e6ed-7307-550e-a402-628bb239dc78
# ╔═╡ 1dbd08e2-db34-5bf8-a106-c541bcb3a27f
# ╔═╡ 20f208df-5c90-511f-9f18-1c884b45b382
# ╔═╡ 55c9cf16-a82f-51ee-981d-56ffa9038a2f
# ╔═╡ 33bc9e3b-81bb-55f3-9d49-b594d61062b1
# ╔═╡ 9c61f60c-442f-5786-b133-91c26d9dfa30
# ╔═╡ dd506291-8f07-5e6a-8a27-d538a43f7137
# ╔═╡ f0eff32a-da42-530e-ba3d-ad417db92e81
