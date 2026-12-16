### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 4
#> section = 1
#> order = 4
#> title = "第 4 章 哈密顿系统 II"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ c90657e6-4f50-54ff-914a-1573a3f50e4e
md"""
# 第 4 章 哈密顿系统 II

对应 Typst 源文件：`04-哈密顿系统II.typ`。

代码来源：`julia/ch04/ch04_*.jl`（共 7 个脚本）。
"""

# ╔═╡ 5521300f-59c9-5683-a34a-79c320c90263
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 0672bbfa-8ea5-5f09-97c4-914dbeab87ed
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

# ╔═╡ d3728566-2a01-525f-a1d8-e7d66d4f44c8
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

# ╔═╡ 3edcabe7-9ad4-50a6-9cec-f9f566a10e5f
md"""
### `ch04_bif_duffing.jl`
"""

# ╔═╡ aebff1e9-dd57-5e3b-9421-8a8b713594d7
let
    _FIGURE_TMP_READY
    # 受迫 Duffing 振子的幅频响应：γ 先升后扫，记录稳态振幅 r
    # 运行（仓库根目录）：julia --project julia/ch04/ch04_bif_duffing.jl
    # 输出：images/bif-duffing.png


    ALPHA, BETA, OMEGA, K = 1.0, -1.0, 1.25, 0.3
    N_STEPS, STEP = 4002, 1e-4
    GAMMA_MAX = N_STEPS * STEP
    T_SAMPLE = 2π / OMEGA
    N_SUB, DT = 200, (2π / OMEGA) / 200
    PARAMS = (alpha=ALPHA, beta=BETA, omega=OMEGA, gamma=0.0, k=K)

    """从 z0 出发积分到 t=T_SAMPLE，返回末态与该时刻的振幅 r。"""
    function sample_radius(gamma, z0)
        p = merge(PARAMS, (gamma=gamma,))
        u = Float64.(z0)
        t = 0.0
        for _ in 1:N_SUB
            k1 = duffing(u, p, t)
            k2 = duffing(u .+ (DT / 2) .* k1, p, t + DT / 2)
            k3 = duffing(u .+ (DT / 2) .* k2, p, t + DT / 2)
            k4 = duffing(u .+ DT .* k3, p, t + DT)
            u = u .+ (DT / 6) .* (k1 .+ 2k2 .+ 2k3 .+ k4)
            t += DT
        end
        return u, hypot(u[1], u[2])
    end

    function create_duffing_bif_plot()
        z = [1.0, 0.0]
        rs_up = Float64[]
        rs_down = Float64[]

        # γ: 0 → γ_max
        for n in 0:(N_STEPS-1)
            z, r = sample_radius(STEP * n, z)
            push!(rs_up, r)
        end
        # γ: γ_max → 0
        for n in 0:(N_STEPS-1)
            z, r = sample_radius(GAMMA_MAX - STEP * n, z)
            push!(rs_down, r)
        end

        fig = Figure(size=(820, 460))
        ax = Axis(fig[1, 1]; xlabel="γ", ylabel="r")
        scatter!(ax, 0:(N_STEPS-1), rs_up; markersize=2, color=:red, label="ramp up")
        scatter!(ax, 0:(N_STEPS-1), rs_down; markersize=2, color=:blue, label="ramp down")
        ax.xticks = (collect(0:1000:4000), ["0.0", "0.1", "0.2", "0.3", "0.4"])
        axislegend(ax; position=:rt)

        return fig
    end

    function main()
        book_theme!()
        fig = create_duffing_bif_plot()
        return fig, Dynamics.save(fig, "bif-duffing")
    end

    _show_result(main())
end

# ╔═╡ 990b7072-6b4d-5de4-a55a-cd95be257e94
md"""
### `ch04_duffing.jl`
"""

# ╔═╡ e1969d62-3fc5-5d3d-afb6-6253f5275191
let
    _FIGURE_TMP_READY
    # 受迫 Duffing 方程的相图与庞加莱截面
    # 运行（仓库根目录）：julia --project julia/ch04/ch04_duffing.jl
    # 输出：images/eq-duffing.png


    P = (alpha=1.0, beta=-1.0, omega=1.25, gamma=0.5, k=0.3)
    T_SPAN = (0.0, 1000.0)
    Z0 = [1.0, 0.0]
    N_PERIOD = 2π / P.omega

    """按驱动周期频闪采样：每个周期内 200 步 RK4，取周期末的状态。"""
    function poincare_samples(n_cycles; n_sub=200)
        u = Float64.(Z0)
        t = 0.0
        h = N_PERIOD / n_sub
        xs, ys = Float64[], Float64[]
        for _ in 1:n_cycles
            for _ in 1:n_sub
                k1 = duffing(u, P, t)
                k2 = duffing(u .+ (h / 2) .* k1, P, t + h / 2)
                k3 = duffing(u .+ (h / 2) .* k2, P, t + h / 2)
                k4 = duffing(u .+ h .* k3, P, t + h)
                u = u .+ (h / 6) .* (k1 .+ 2k2 .+ 2k3 .+ k4)
                t += h
            end
            push!(xs, u[1])
            push!(ys, u[2])
        end
        return xs, ys
    end

    function create_duffing_plot()
        traj, _ = solve_traj(duffing, Z0, P, T_SPAN, 10001)

        fig = Figure(size=(820, 390))
        ax1 = Axis(fig[1, 1]; xlabel="x", ylabel="y", title="Phase portrait")
        lines!(ax1, traj[1, :], traj[2, :]; color=:red, linewidth=0.2)

        n_cycles = floor(Int, (T_SPAN[2] - T_SPAN[1]) / N_PERIOD)
        xs, ys = poincare_samples(n_cycles)
        ax2 = Axis(fig[1, 2]; xlabel="x", ylabel="y", title="Poincaré section")
        scatter!(ax2, xs, ys; color=:blue, markersize=2)

        return fig
    end

    function main()
        book_theme!()
        fig = create_duffing_plot()
        return fig, Dynamics.save(fig, "eq-duffing")
    end

    _show_result(main())
end

# ╔═╡ 94d6ffe3-82ff-53e2-ad79-7f372c136bb6
md"""
### `ch04_duffing_phase.jl`
"""

# ╔═╡ a85fcd41-4d5a-5ce4-bc54-878e66258dad
let
    _FIGURE_TMP_READY
    # Duffing 方程（Γ = 0，阻尼 k = 0.3）的相图：双阱、鞍点与分界线
    # 运行（仓库根目录）：julia --project julia/ch04/ch04_duffing_phase.jl
    # 输出：images/duffing-phase.png
    #
    # 系统（正文第 4 章例，α = 1, β = -1, k = 0.3, Γ = 0）：
    #   ẋ = y,   ẏ = x - x³ - 0.3 y
    # 临界点：O = (0,0) 鞍（λ ≈ 0.86 / -1.16），M = (-1,0) 与 N = (1,0) 稳定焦点。
    # 鞍点 O 的稳定流形 W^s(O) 即两个吸引盆的分界：数值上从 O ± δ·v_s 沿
    # 反向流积分（时间反演后 v_s 成为不稳定方向），得到贯穿双阱的分界线。


    K = 0.3
    f(u) = [u[2], u[1] - u[1]^3 - K * u[2]]

    function step(u, h)
        k1 = f(u)
        k2 = f(u .+ h/2 .* k1)
        k3 = f(u .+ h/2 .* k2)
        k4 = f(u .+ h .* k3)
        return u .+ h/6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    end

    function flow(u0, h, n)
        pts = [copy(u0)]
        u = Float64.(u0)
        for _ in 1:n
            u = step(u, h)
            (abs(u[1]) > 6 || abs(u[2]) > 6) && break
            push!(pts, copy(u))
        end
        return pts
    end

    function main()
        book_theme!()
        # 鞍点 O 的稳定特征向量（λ_s = (-0.3 - √4.09)/2 ≈ -1.161）
        ls = (-K - sqrt(K^2 + 4)) / 2
        vs = [1.0, ls] / norm([1.0, ls])
        δ = 1e-3

        # 分界线两端：O ± δ·v_s 沿反向流（h < 0）延伸
        sep_p = flow(δ .* vs, -0.002, 6000)
        sep_m = flow(-δ .* vs, -0.002, 6000)
        # 两个吸引盆内的典型轨线（取各阱环内点，避免远场绕环）
        tr_r = flow([1.25, 0.45], 0.002, 30000)
        tr_l = flow([-1.25, 0.45], 0.002, 30000)

        fig = Figure(size=(680, 460))
        ax = Axis(fig[1, 1]; xlabel="x", ylabel="y",
            limits=(-2.1, 2.1, -1.9, 1.9), aspect=1.0)
        toxy(pts) = (first.(pts), last.(pts))
        for pts in [sep_p, sep_m]
            x, y = toxy(pts)
            lines!(ax, x, y; color=:dimgray, linewidth=1.5)
        end
        for pts in [tr_r, tr_l]
            x, y = toxy(pts)
            lines!(ax, x, y; color=:steelblue4, linewidth=0.9)
        end
        scatter!(ax, [-1.0, 1.0], [0.0, 0.0]; markersize=6, color=:crimson)  # M, N
        scatter!(ax, [0.0], [0.0]; marker=:xcross, markersize=9, color=:black) # O
        text!(ax, Point2f(1.09, 0.03); text="N", fontsize=11, align=(:left, :bottom), color=:black)
        text!(ax, Point2f(-1.09, 0.03); text="M", fontsize=11, align=(:right, :bottom), color=:black)
        text!(ax, Point2f(0.09, 0.07); text="O", fontsize=11, align=(:left, :bottom), color=:black)

        return fig, Dynamics.save(fig, "duffing-phase")
    end

    _show_result(main())
end

# ╔═╡ 05d94550-4ad3-5872-8659-473741b3fbf4
md"""
### `ch04_hamiltonian2.jl`
"""

# ╔═╡ ffc1951e-e1a6-5595-a4cb-af2b3f5d8bd3
let
    _FIGURE_TMP_READY
    # 四维哈密顿系统的三维轨道投影 (p1, q1, q2)
    # 运行（仓库根目录）：julia --project julia/ch04/ch04_hamiltonian2.jl
    # 输出：images/hamiltonian2.png


    P = (w1=sqrt(2.0), w2=1.0)
    Z0 = [0.5, 1.5, 0.5, 0.0]

    function create_hamiltonian2_plot()
        traj, _ = solve_traj(hamiltonian_4d, Z0, P, (0.0, 100.0), 10001)
        idx = 1:5:10001

        fig = Figure(size=(700, 560))
        ax = Axis3(fig[1, 1]; xlabel="p₁", ylabel="q₁", zlabel="q₂",
            title="H=1.365416000")
        lines!(ax, traj[1, idx], traj[3, idx], traj[4, idx]; color=:blue, linewidth=0.5)

        return fig
    end

    function main()
        book_theme!()
        fig = create_hamiltonian2_plot()
        return fig, Dynamics.save(fig, "hamiltonian2")
    end

    _show_result(main())
end

# ╔═╡ 50ea1078-d2b6-51c8-89ad-2698b3572dd6
md"""
### `ch04_map_poincare.jl`
"""

# ╔═╡ 8361806c-013f-5da3-a5c7-d7b093bbc429
let
    _FIGURE_TMP_READY
    # 庞加莱截面概念图：螺旋轨线自 Σ（正 x 轴）出发绕行，每圈交回截面一次
    # 运行（仓库根目录）：julia --project julia/ch04/ch04_map_poincare.jl
    # 输出：images/poincare-sec.png


    function main()
        book_theme!()
        traj, _ = solve_traj(poincare_derivatives, [1.0, 0.0], NamedTuple(),
            (0.0, 6.4 * pi), 6001)
        xs, ys = traj[1, :], traj[2, :]

        fig = Figure(size=(620, 460))
        ax = Axis(fig[1, 1]; xlabel="x", ylabel="y",
            limits=((-1.15, 1.3), (-1.15, 1.15)), aspect=DataAspect(),
            xticklabelsize=15, yticklabelsize=15)

        lines!(ax, xs, ys; color=:black, linewidth=1.3)

        # 截面射线 Σ：正 x 轴
        lines!(ax, [0.0, 1.1], [0.0, 0.0]; color=:black, linewidth=1.8)

        # 数值求返回点：逆时针流在正 x 轴上 y 由负穿正（截面方向约定）
        hits = Float64[1.0]   # 起点 (1,0) 本身即 r0
        for i in firstindex(xs):(lastindex(xs)-1)
            if ys[i] < 0 <= ys[i+1] && xs[i] > 0
                w = -ys[i] / (ys[i+1] - ys[i])
                push!(hits, xs[i] + w * (xs[i+1] - xs[i]))
            end
        end
        scatter!(ax, hits, zeros(length(hits)); color=:crimson, markersize=5,
            marker=:circle, strokecolor=:white, strokewidth=0.6)

        text!(ax, Point2f(1.12, 0.0); text=rich("Σ"),
            align=(:left, :bottom), fontsize=17)
        text!(ax, Point2f(1.0, -0.055); text=rich("r", subscript("0")),
            align=(:center, :top), fontsize=16)
        text!(ax, Point2f(hits[2], 0.05); text=rich("r", subscript("1")),
            align=(:center, :bottom), fontsize=16)
        text!(ax, Point2f(-0.02, -0.055); text="0",
            align=(:right, :top), fontsize=15)

        return fig, Dynamics.save(fig, "poincare-sec")
    end

    _show_result(main())
end

# ╔═╡ 0d5385e9-07e5-56c1-895a-64cc5e9e030a
md"""
### `ch04_map_poincare_pts.jl`
"""

# ╔═╡ a5a03cff-76ff-5af6-aee9-723b40b9c7e0
let
    _FIGURE_TMP_READY
    # 庞加莱截面的逐周期半径：打印 9 个采样值
    # 运行（仓库根目录）：julia --project julia/ch04/ch04_map_poincare_pts.jl
    # 无输出图片；stdout 打印 i = x_i。


    function main()
        N = 900001
        traj, _ = solve_traj(poincare_dx_dt, [1.0, 0.0], NamedTuple(), (0.0, 18π), N)
        for i in 0:8
            println("$i = $(traj[1, 100000 * i + 1])")
        end
        return traj
    end

    _show_result(main())
end

# ╔═╡ 74ba3e6b-8f9b-5c8a-8a26-f6389efd70dc
md"""
### `ch04_poincare_sec2.jl`
"""

# ╔═╡ 1640d8b3-a89c-513f-b0eb-14711fb5c29a
let
    _FIGURE_TMP_READY
    # 案例系统 r(θ)=r0/(1+r0·θ) 的庞加莱截面验证图：
    # (a) 相平面螺旋轨线 + 截面射线 Σ + 返回点；(b) 返回映射 P(r)=r/(1+2πr) 的蛛网下降
    # 运行（仓库根目录）：julia --project julia/ch04/ch04_poincare_sec2.jl
    # 输出：images/poincare-sec2.png


    TWOPI = 2 * pi

    # 解析返回映射（正文公式 P(r)=r/(1+2πr)，不做数值积分）
    pmap(r) = r / (1 + TWOPI * r)
    returns(r0, k) = reduce((x, _) -> pmap(x), 1:k; init=r0)

    function main()
        book_theme!()
        r0 = 1.0
        fig = Figure(size=(760, 340))

        # ── (a) 相平面：从 Σ 出发的螺旋 ──────────────────────────
        axa = Axis(fig[1, 1]; limits=((-1.15, 1.2), (-1.1, 1.1)), aspect=DataAspect(),
            xticklabelsize=15, yticklabelsize=15)

        # 两条起点不同的轨线（θ 即时间，一圈 2π，解析解 r(θ)=r0/(1+r0 θ)）
        for rv in (1.0, 0.55)
            th = range(0, 4 * TWOPI, 1400)
            rr = rv ./ (1 .+ rv .* th)
            lines!(axa, rr .* cos.(th), rr .* sin.(th); color=:black, linewidth=1.3)
        end

        # 截面射线 Σ：正 x 轴 0 < x ≤ 1
        lines!(axa, [0.0, 1.0], [0.0, 0.0]; color=:black, linewidth=1.8)

        # r0=1 出发的历次返回点（红）
        pts = [returns(r0, k) for k in 0:6]
        scatter!(axa, pts, zeros(length(pts));
            color=:crimson, markersize=5, marker=:circle,
            strokecolor=:white, strokewidth=0.6)

        text!(axa, Point2f(0.0, -0.06); text="0", align=(:right, :top), fontsize=16)
        text!(axa, Point2f(r0, -0.06); text=rich("r", subscript("0")),
            align=(:center, :top), fontsize=16)
        text!(axa, Point2f(pts[2], 0.05); text=rich("r", subscript("1")),
            align=(:center, :bottom), fontsize=16)
        text!(axa, Point2f(1.05, 0.02); text=rich("Σ"), align=(:left, :bottom), fontsize=17)

        axa.xlabelvisible = false
        axa.ylabelvisible = false
        axa.xticklabelsvisible = false
        axa.yticklabelsvisible = false
        axa.xticksvisible = false
        axa.yticksvisible = false

        # ── (b) 返回映射 P 的蛛网：代数收敛 1/n ──────────────────
        axb = Axis(fig[1, 2]; xlabel="r", ylabel="P(r)",
            limits=((0, 1), (0, 1)), aspect=DataAspect(),
            xticklabelsize=15, yticklabelsize=15)
        rg = range(0, 1, 200)
        lines!(axb, rg, rg; color=:gray40, linewidth=1.0)          # y = x 对角线
        lines!(axb, rg, pmap.(rg); color=:black, linewidth=1.4)    # P 曲线

        # 蛛网：从 (r0,r0) 竖直到 P 曲线、水平回对角线，循环 8 次
        x, y = r0, r0
        webx = Float64[x]
        weby = Float64[y]
        for _ in 1:8
            y = pmap(x)
            push!(webx, x)
            push!(weby, y)     # 竖直段终点（P 曲线上）
            push!(webx, y)
            push!(weby, y)     # 水平段终点（对角线上）
            x = y
        end
        lines!(axb, webx, weby; color=:crimson, linewidth=1.0)
        scatter!(axb, webx[1:2:end], weby[1:2:end]; color=:crimson, markersize=4)

        return fig, Dynamics.save(fig, "poincare-sec2")
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ c90657e6-4f50-54ff-914a-1573a3f50e4e
# ╔═╡ 5521300f-59c9-5683-a34a-79c320c90263
# ╔═╡ 0672bbfa-8ea5-5f09-97c4-914dbeab87ed
# ╔═╡ d3728566-2a01-525f-a1d8-e7d66d4f44c8
# ╔═╡ 3edcabe7-9ad4-50a6-9cec-f9f566a10e5f
# ╔═╡ aebff1e9-dd57-5e3b-9421-8a8b713594d7
# ╔═╡ 990b7072-6b4d-5de4-a55a-cd95be257e94
# ╔═╡ e1969d62-3fc5-5d3d-afb6-6253f5275191
# ╔═╡ 94d6ffe3-82ff-53e2-ad79-7f372c136bb6
# ╔═╡ a85fcd41-4d5a-5ce4-bc54-878e66258dad
# ╔═╡ 05d94550-4ad3-5872-8659-473741b3fbf4
# ╔═╡ ffc1951e-e1a6-5595-a4cb-af2b3f5d8bd3
# ╔═╡ 50ea1078-d2b6-51c8-89ad-2698b3572dd6
# ╔═╡ 8361806c-013f-5da3-a5c7-d7b093bbc429
# ╔═╡ 0d5385e9-07e5-56c1-895a-64cc5e9e030a
# ╔═╡ a5a03cff-76ff-5af6-aee9-723b40b9c7e0
# ╔═╡ 74ba3e6b-8f9b-5c8a-8a26-f6389efd70dc
# ╔═╡ 1640d8b3-a89c-513f-b0eb-14711fb5c29a
