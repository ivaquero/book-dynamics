### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 12
#> section = 1
#> order = 12
#> title = "第 12 章 延迟效应"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ f82ddc88-6a4d-5b18-b0d8-b42db7d0bd00
md"""
# 第 12 章 延迟效应

对应 Typst 源文件：`12-延迟效应.typ`。

代码来源：`julia/ch12/ch12_*.jl`（共 5 个脚本）。
"""

# ╔═╡ d597f5a2-b0a0-553b-8c49-d94e0820019d
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 60bf6979-b619-50cd-841d-24f476f522f4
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

# ╔═╡ 0eedbced-e51c-56ab-bb0b-81b217010324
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

# ╔═╡ da5117b8-d290-5b3d-9c57-da4b42ae10da
md"""
### `ch12_dde_switch.jl`
"""

# ╔═╡ 14de9438-807d-5796-ad52-cd1fd6756e66
let
    _FIGURE_TMP_READY
    # 第 12 章：延迟方程 x' = -x(t-τ) 的稳定性切换
    # 运行（仓库根目录）：julia --project julia/ch12/ch12_dde_switch.jl
    # 输出：images/dde-switch.png


    """分段 Euler（时间步法）：x' = -x(t-τ)，历史 x=1。"""
    function solve_steps(tau, t_end, dt)
        n = round(Int, t_end / dt)
        n_tau = round(Int, tau / dt)
        x = ones(n + 1)
        for i in 2:(n+1)
            x[i] = x[i-1] - dt * x[max(i - n_tau, 1)]
        end
        return (0:n) .* dt, x
    end

    function main()
        book_theme!()
        taus = collect(range(0.05, 4.0; length=800))
        root = [lambertw0(-τ) / τ for τ in taus]

        fig = Figure(size=(620, 440))
        ax_r = Axis(fig[1, 1]; xlabel="τ", ylabel="eigenvalue", limits=(nothing, nothing, -1.6, 1.6))
        lines!(ax_r, taus, real.(root); color=:black, linewidth=1.2, label="Re λ")
        lines!(ax_r, taus, imag.(root); color="#7b3294", linestyle=:dash, linewidth=1.0,
            label="Im λ")
        hlines!(ax_r, 0.0; color=:gray, linewidth=0.8)
        vlines!(ax_r, π / 2; color="#d7301f", linestyle=:dot, linewidth=1.2)
        text!(ax_r, π / 2 + 0.12, 0.6; text="τ = π/2", color="#d7301f", fontsize=9)
        axislegend(ax_r; position=:rb)

        ax_x = Axis(fig[2, 1]; xlabel="t", ylabel="x(t)")
        for (tau, color, label) in ((1.0, "#1f77b4", "τ = 1 < π/2"),
            (2.0, "#ff7f0e", "τ = 2 > π/2"))
            t, x = solve_steps(tau, 30.0, 0.002)
            lines!(ax_x, t, x; color=color, linewidth=1.1, label=label)
        end
        hlines!(ax_x, 0.0; color=:gray, linewidth=0.8)
        axislegend(ax_x; position=:lt)

        fig, Dynamics.save(fig, "dde-switch")
    end

    _show_result(main())
end

# ╔═╡ f003d34d-1517-53f2-a8ab-c82a2aa4448e
md"""
### `ch12_lv_delay.jl`
"""

# ╔═╡ 3856a502-0dfa-5a13-8061-2cef9a306128
let
    _FIGURE_TMP_READY
    # 时滞 Lotka–Volterra 捕食者妊娠期的分岔级联：τ = 1, 1.2, 1.25, 1.5 的相平面
    # 运行（仓库根目录）：julia --project julia/ch12/ch12_lv_delay.jl
    # 输出：images/lv-delay.png
    #
    # 模型（正文第 12 章，r₁ = r₂ = 1, a₁₁ = a₁₂ = 1, a₂₁ = 2, a₂₂ = 1）：
    #   ẋ(t) = x(t)·(r₁ - a₁₁·x(t-τ) - a₁₂·y(t-τ))
    #   ẏ(t) = y(t)·(-r₂ + a₂₁·x(t-τ) - a₂₂·y(t-τ))
    # 正文断言：τ = 1 简单极限环；1.2 周期 2；1.25 周期 4；1.5 混沌。
    # 数值方法：定步长 RK4 的步段法，dt = 0.005 使四个 τ 均为 dt 整数倍；
    # RK 中间阶段的延迟值在相邻历史网格点上线性插值。


    R1, R2 = 1.0, 1.0
    A11, A12, A21, A22 = 1.0, 1.0, 2.0, 1.0
    DT = 0.005

    function f(u, ud)
        x, y = u
        xd, yd = ud
        return [x * (R1 - A11 * xd - A12 * yd),
            y * (-R2 + A21 * xd - A22 * yd)]
    end

    function orbit(tau; t_end=400.0, discard=150.0)
        k = round(Int, tau / DT)                  # 延迟网格数（τ = k·DT）
        N = round(Int, t_end / DT)
        # 列 j 对应时间 (j - k - 1)·DT；j ≤ k+1 为常数历史段
        U = Matrix{Float64}(undef, 2, N + k + 1)
        U[1, 1:(k+1)] .= 0.8
        U[2, 1:(k+1)] .= 0.5
        for n in 0:(N-1)
            cn = n + k + 1                        # u(n·dt) 所在列
            lag0 = view(U, :, n + 1)              # u((n-k)·dt)
            lag1 = 0.5 .* (U[:, n+1] .+ U[:, n+2])   # 半步延迟（插值）
            lag2 = view(U, :, n + 2)              # u((n-k+1)·dt)
            u0 = view(U, :, cn)
            k1 = f(u0, lag0)
            k2 = f(u0 .+ DT / 2 .* k1, lag1)
            k3 = f(u0 .+ DT / 2 .* k2, lag1)
            k4 = f(u0 .+ DT .* k3, lag2)
            U[:, cn+1] = u0 .+ DT / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        end
        j0 = round(Int, discard / DT) + k + 1
        return @view(U[:, j0:end])
    end

    function main()
        book_theme!()
        taus = [1.0, 1.2, 1.25, 1.5]
        panels = ["(a)  τ = 1", "(b)  τ = 1.2", "(c)  τ = 1.25", "(d)  τ = 1.5"]
        pos = [(1, 1), (1, 2), (2, 1), (2, 2)]   # a 左上 b 右上 c 左下 d 右下

        fig = Figure(size=(660, 560))
        for (tau, lab, (r, c)) in zip(taus, panels, pos)
            M = orbit(tau)
            colax = axes(M, 2)
            M = M[:, first(colax):8:last(colax)]  # 作图抽稀（积分仍用全分辨率）
            ax = Axis(fig[r, c]; title=lab, titlealign=:left,
                xlabel="x(t)", ylabel="y(t)", limits=(0, 2, 0, 5))
            lines!(ax, M[1, :], M[2, :]; color=:steelblue4, linewidth=0.8)
        end

        return fig, Dynamics.save(fig, "lv-delay")
    end

    _show_result(main())
end

# ╔═╡ 3fbcb171-bcf7-59d1-92b9-e9b86f2d1c99
md"""
### `ch12_lv_section.jl`
"""

# ╔═╡ 046fdba2-4500-5da7-824f-eb5f924299c8
let
    _FIGURE_TMP_READY
    # 时滞 Lotka–Volterra 妊娠模型的周期判据：截面最小时移（正文 12:155–160）
    # 运行（仓库根目录）：julia --project julia/ch12/ch12_lv_section.jl
    # 输出：stdout（无配图；成图见 julia/ch12/ch12_lv_delay.jl）
    #
    # 正文的判据：对每个 τ，积分到 t_end 后丢弃前段暂态，取 y 上穿平衡值 y* = 1/3 时
    # 记录的 x 序列 s，令周期 p = 满足 max|s[i+p] - s[i]| 足够小的最小正整数 p；
    # 找不到则报 0（非周期）。聚簇数（cluster_means 的长度）与 p 互为校验。
    #
    # 与成图脚本 ch12_lv_delay.jl 的差异在积分长度：那里 dt = 0.005、t_end = 400 只够
    # 画出 (a)–(c) 三格的环，τ = 1.25 的周期 4 与 τ = 1.5 的共存结构都必须把暂态丢弃段
    # 拉长到 t ≈ 10³ 才判得准。判据本身已固化在 Dynamics 包与 test/baselines/ch12.jl。
    # 模型参数：r₁ = r₂ = a₁₁ = a₁₂ = a₂₂ = 1、a₂₁ = 2，平衡点 (2/3, 1/3)，τ_c ≈ 0.807。


    LV = (r1=1.0, r2=1.0, a11=1.0, a12=1.0, a21=2.0, a22=1.0)
    YSTAR = 1 / 3

    "返回 (最小时移 p, 截面簇值, 截面点数, 时滞步数 lag)。"
    function lv_section(τ; dt=0.0025, t_end=2500.0, discard=1250.0, hist=[0.8, 0.5])
        lag = round(Int, τ / dt)          # 要求 τ 是 dt 的整数倍
        U = dde_rk4(lv_gestation, hist, LV, dt, round(Int, t_end / dt), lag)
        ts = (0:(size(U, 2)-lag-1)) .* dt
        tc, xs = crossings(ts, U[2, :], U[1, :], YSTAR)
        s = xs[tc .> discard]
        (p=section_period(s), cl=cluster_means(s), n=length(s), lag=lag)
    end

    function main()
        println("时滞 LV：y 上穿 y* = 1/3 的截面，最小时移判据（dt = 0.0025, t_end = 2500, discard = 1250）")
        println("常数历史段取 (x, y) = (0.8, 0.5)\n")
        @printf("%8s %8s %8s  %s\n", "τ", "截面点", "周期 p", "截面簇值")
        for τ in (1.0, 1.2, 1.22, 1.24, 1.25, 1.26, 1.35, 1.40, 1.45, 1.5)
            r = lv_section(τ)
            vals = join((@sprintf("%.6f", c) for c in first(r.cl, min(6, length(r.cl)))), " ")
            more = length(r.cl) > 6 ? " …（无重复，非周期）" : ""
            @printf("%8.3f %8d %8d  %s%s\n", τ, r.n, r.p, vals, more)
        end
        # 积累点敏感性：τ = 1.255 正落在 4 → 8 的分岔附近，判据给 8 还是 16 取决于
        # dt 把 τ 舍入到哪个有效值（要求 τ = lag·dt，lag 为整数）。
        println("\n积累点敏感性（τ = 1.255，dt 决定有效时滞 τ_eff = lag·dt）：")
        for (dt, t_end, discard) in ((0.002, 6000.0, 4000.0), (0.0025, 2500.0, 1250.0), (0.001, 8000.0, 5000.0))
            r = lv_section(1.255; dt=dt, t_end=t_end, discard=discard)
            @printf("  dt = %.4f → lag = %d, τ_eff = %.4f → p = %2d（%d 个截面簇）\n",
                dt, r.lag, round(r.lag * dt; digits=4), r.p, length(r.cl))
        end
        println("  正文的周期 8 对应 τ_eff = 1.254 一档；τ_eff = 1.2550 已接近 8 → 16，")
        println("  13 个簇说明轨道尚未收敛到干净周期——积累点附近判据对数值设置本就敏感。")
        println("\n多稳共存检查（τ = 1.5，同积分长度）：")
        for hist in ([0.8, 0.5], [1.2, 0.2], [0.5, 1.5], [1.5, 1.0])
            r = lv_section(1.5; hist=hist)
            @printf("  历史 %-12s → p = %d（%d 个截面簇）\n", string(hist), r.p, length(r.cl))
        end
        println("\n步长稳健性检查（τ = 1.25，判据均为 p = 4；τ 须为 dt 的整数倍）：")
        for (dt, t_end, discard) in ((0.005, 4000.0, 2000.0), (0.0025, 2500.0, 1250.0), (0.002, 4000.0, 2000.0))
            r = lv_section(1.25; dt=dt, t_end=t_end, discard=discard)
            @printf("  dt = %.4f, t_end = %.0f, discard = %.0f → p = %d\n", dt, t_end, discard, r.p)
        end
        println("\n暂态不足的陷阱（原图脚本设置 dt = 0.005, t_end = 400, discard = 150）：")
        r = lv_section(1.25; dt=0.005, t_end=400.0, discard=150.0)
        @printf("  τ = 1.25 → p = %d（%d 个截面簇），并非周期 4 —— 轨道尚未收敛\n", r.p, length(r.cl))
    end

    _show_result(main())
end

# ╔═╡ a03bf71f-3621-5e3f-be58-8f39430438b5
md"""
### `ch12_mckey.jl`
"""

# ╔═╡ cc4a5268-f7c7-5812-88df-d486db5c462f
let
    _FIGURE_TMP_READY
    # 第 12 章：Mackey–Glass 方程随 Hill 指数 n 的失稳（动画改静态快照）
    # 运行（仓库根目录）：julia --project julia/ch12/ch12_mckey.jl
    # 输出：images/mckey-glass-n.png


    function main()
        book_theme!()
        ts = collect(range(0.0, 10.0; length=1000))
        p_base = (L=6.0, Vmax=16.0)

        fig = Figure(size=(760, 620))
        for (i, n) in enumerate(1:9)
            row, col = divrem(i - 1, 3)
            ax = Axis(fig[row+1, col+1]; xlabel="time", ylabel="X",
                title="n = $n", limits=(0, 10, 0, 4))
            x = euler_delay(mckey_glass, 2.0, merge(p_base, (n=Float64(n),)), 0.01,
                length(ts), 0.2; history_value=0.5)
            lines!(ax, ts, x; color=:black, linewidth=0.9)
        end

        fig, Dynamics.save(fig, "mckey-glass-n")
    end

    _show_result(main())
end

# ╔═╡ 0d899882-a637-537b-a64c-744342cd8563
md"""
### `ch12_mckey_.jl`
"""

# ╔═╡ 0cc7a34f-ff73-55ef-9819-fe126e4662fc
let
    _FIGURE_TMP_READY
    # 第 12 章：Mackey–Glass 在 (τ, n) 平面上的振荡/收敛分区
    # 运行（仓库根目录）：julia --project julia/ch12/ch12_mckey_.jl
    # 输出：images/mckey-stability.png
    # 与正文 12.x 的解析门槛 τ_c(n) 对应：数值分区（灰度）+ 理论边界（红线）+
    # ch12_mckey.jl 所用切线 τ = 0.2（蓝虚线），三线互证。


    L = 6.0
    VMAX = 16.0

    # 唯一正平衡点：VMAX·X^(n+1) − L·X^n − L = 0，根在 [0.5, 2]，二分求解
    function equilibrium(n)
        g = x -> VMAX * x^(n + 1) - L * x^n - L
        lo, hi = 0.5, 2.0
        for _ in 1:80
            mid = (lo + hi) / 2
            if g(lo) * g(mid) <= 0
                hi = mid
            else
                lo = mid
            end
        end
        return (lo + hi) / 2
    end

    # 正文推导的临界时滞：c0 = L/X*，c1 = n·c0/(1+X*^n)，
    # c1 ≤ c0 时对任意 τ 稳定（返回 Inf）；否则 τ_c = arccos(−c0/c1)/√(c1²−c0²)
    function tau_c(n)
        xstar = equilibrium(n)
        c0 = L / xstar
        c1 = n * c0 / (1 + xstar^n)
        c1 <= c0 && return Inf
        return acos(-c0 / c1) / sqrt(c1^2 - c0^2)
    end

    # 数值判据：从平衡点出发积分 t ∈ [0, total·h]，弃前段暂态，
    # 尾段振幅（max − min）超过阈值即判为自持振荡
    function oscillates(n, τ; h=0.01, total=4000, tail=1500, thresh=0.05)
        x = euler_delay(mckey_glass, 2.0, (n=n, L=L, Vmax=VMAX), h, total, τ;
            history_value=equilibrium(n))
        tailv = @view x[(total-tail+1):total]
        return (maximum(tailv) - minimum(tailv)) > thresh
    end

    function main()
        book_theme!()
        tau_list = collect(0.02:0.01:1.0)
        n_list = collect(1:10)
        matrix = zeros(Int, length(tau_list), length(n_list))

        for (i, τ) in enumerate(tau_list), (j, n) in enumerate(n_list)
            matrix[i, j] = oscillates(n, τ) ? 1 : 0
        end

        # 自检：解析边界应与正文数值 τ_c(2,3,4) ≈ 0.71/0.23/0.14 吻合
        for n in 2:4
            @printf("τ_c(%d) = %.3f\n", n, tau_c(n))
        end
        # 自检：τ = 0.2 一列应从 n = 4 起转为振荡
        col = [matrix[searchsorted(tau_list, 0.2)[1], j] for j in eachindex(n_list)]
        @printf("τ=0.2 列振荡起点 n = %d\n", findfirst(>(0), col))

        fig = Figure(size=(520, 380))
        ax = Axis(fig[1, 1]; xlabel="τ", ylabel="n", limits=(0, 1.0, 0.5, 10.5))
        heatmap!(ax, tau_list, n_list, Float64.(matrix);
            colormap=cgrad([:white, :black]))
        curve = [(tau_c(n), n) for n in 2:10 if isfinite(tau_c(n))]
        lines!(ax, [p[1] for p in curve], [p[2] for p in curve];
            color=:crimson, linewidth=1.8, label="analytic τ_c (n)")
        lines!(ax, [0.2, 0.2], [0.5, 10.5]; color=:royalblue,
            linewidth=1.2, linestyle=:dash, label="τ = 0.2 slice")
        axislegend(ax; position=:rb)

        fig, Dynamics.save(fig, "mckey-stability")
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ f82ddc88-6a4d-5b18-b0d8-b42db7d0bd00
# ╔═╡ d597f5a2-b0a0-553b-8c49-d94e0820019d
# ╔═╡ 60bf6979-b619-50cd-841d-24f476f522f4
# ╔═╡ 0eedbced-e51c-56ab-bb0b-81b217010324
# ╔═╡ da5117b8-d290-5b3d-9c57-da4b42ae10da
# ╔═╡ 14de9438-807d-5796-ad52-cd1fd6756e66
# ╔═╡ f003d34d-1517-53f2-a8ab-c82a2aa4448e
# ╔═╡ 3856a502-0dfa-5a13-8061-2cef9a306128
# ╔═╡ 3fbcb171-bcf7-59d1-92b9-e9b86f2d1c99
# ╔═╡ 046fdba2-4500-5da7-824f-eb5f924299c8
# ╔═╡ a03bf71f-3621-5e3f-be58-8f39430438b5
# ╔═╡ cc4a5268-f7c7-5812-88df-d486db5c462f
# ╔═╡ 0d899882-a637-537b-a64c-744342cd8563
# ╔═╡ 0cc7a34f-ff73-55ef-9819-fe126e4662fc
