### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 8
#> section = 1
#> order = 8
#> title = "第 8 章 连续型混沌"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 3e081888-2256-5448-b17a-52ad133282d2
md"""
# 第 8 章 连续型混沌

对应 Typst 源文件：`08-连续型混沌.typ`。

代码来源：`julia/ch08_*.jl`（共 9 个脚本）。
"""

# ╔═╡ 26f9221b-b884-5243-b357-b7b9a4a1ca8b
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 9df41b5f-4a60-5a6b-964d-4ae151142571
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

# ╔═╡ 44d9c261-e2a4-5cc1-b563-3b2f399be961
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

# ╔═╡ 74a61816-8fbd-5f92-bc29-d8befc7f5058
md"""
### `ch08_att_clarinet.jl`
"""

# ╔═╡ 32ec3fe2-2c59-56de-9382-4fa9f78fb587
let
    _FIGURE_TMP_READY
    # 单簧管哨片吸引子：多初值轨迹随参数 a 变化
    # python 原脚本为动画，此处取 4 个代表性 a 的静态快照
    # 运行（仓库根目录）：julia --project julia/ch08_att_clarinet.jl
    # 输出：images/attr-clarinet.png


    A_VALUES = (1.9, 1.2, 0.5, 0.1)

    function initial_conditions(n_angles=5, outer=1.5, inner=0.05)
        pts = Float64[]
        for θ in range(0, 2π; length=n_angles)
            push!(pts, outer * cos(θ), outer * sin(θ), inner * cos(θ), inner * sin(θ))
        end
        return [(pts[i], pts[i+1]) for i in 1:2:length(pts)]
    end

    function create_clarinet_plot()
        fig = Figure(size=(1000, 360))
        axs = [Axis(fig[1, i]; title="a = $a", xlabel="x", ylabel="y",
            limits=(-2, 2, -1, 1)) for (i, a) in enumerate(A_VALUES)]
        colors = cgrad(:viridis, 10)
        for (ax, a) in zip(axs, A_VALUES)
            for (k, u0) in enumerate(initial_conditions())
                traj, = solve_traj(clarinet, collect(u0), (a=a,), (0.0, 10.0), 500)
                lines!(ax, traj[1, :], traj[2, :]; color=colors[k], linewidth=0.6)
            end
        end
        return fig, axs
    end

    function main()
        book_theme!()
        fig, _ = create_clarinet_plot()
        return fig, Dynamics.save(fig, "attr-clarinet")
    end

    _show_result(main())
end

# ╔═╡ b5ef85c5-4fcd-5bcb-9ffd-b6b602c61656
md"""
### `ch08_att_hpg.jl`
"""

# ╔═╡ 414f3a9f-906a-5297-a010-1a90aa9e928e
let
    _FIGURE_TMP_READY
    # Hindmarsh–Rose 系统：3D 极限环 + 向量场箭头，以及 2D 子系统相图
    # 运行（仓库根目录）：julia --project julia/ch08_att_hpg.jl
    # 输出：images/attr-hpg.png


    function main()
        book_theme!()
        # 3D：Euler 1000 步，步长 0.1
        traj, = euler_fixed(HPG, [1.0, 0.2, 2.0], NamedTuple(), 0.1, 1000)
        derivs = [HPG(traj[:, i], 0.0) for i in axes(traj, 2)]
        d = reduce(hcat, derivs)

        # 2D：5 个角度 × 外/内半径，共 10 条轨迹
        coords = Float64[]
        for θ in range(0, 2π; length=5)
            append!(coords, [1.5 * cos(θ), 1.5 * sin(θ), 0.05 * cos(θ), 0.05 * sin(θ)])
        end

        fig = Figure(size=(980, 440))
        ax1 = Axis3(fig[1, 1]; xlabel="P", ylabel="H", zlabel="G",
            title="Limit Cycle of HPG")
        lines!(ax1, traj[1, :], traj[2, :], traj[3, :]; color=:red, label="Limit Cycle of HPG")
        for i in (100, 500, 900)
            arrows3d!(ax1, [traj[1, i]], [traj[2, i]], [traj[3, i]],
                [d[1, i]], [d[2, i]], [d[3, i]]; color=:red)
        end

        ax2 = Axis(fig[1, 2]; xlabel="H", ylabel="G")
        for k in 1:2:length(coords)
            t2, = solve_traj(HPG2, [coords[k], coords[k+1]], NamedTuple(),
                (0.0, 100.0), 1000)
            lines!(ax2, t2[1, :], t2[2, :]; linewidth=0.5)
        end
        return fig, Dynamics.save(fig, "attr-hpg")
    end

    _show_result(main())
end

# ╔═╡ fcb5b834-ba9b-5a48-a725-5cc5ddf7a7ac
md"""
### `ch08_att_lorenz.jl`
"""

# ╔═╡ 1278ff35-7c69-5e60-a715-19302f9e32e3
let
    _FIGURE_TMP_READY
    # Lorenz 吸引子三维轨迹
    # 运行（仓库根目录）：julia --project julia/ch08_att_lorenz.jl
    # 输出：images/attr-lorenz.png


    function main()
        book_theme!()
        p = (sigma=10.0, beta=2.667, rho=28.0)
        traj, = solve_traj(lorenz, [0.0, 1.0, 1.05], p, (0.0, 100.0), 10000)

        fig = Figure(size=(620, 520))
        ax = Axis3(fig[1, 1]; xlabel="x", ylabel="y", zlabel="z", title="Lorenz Attractor")
        lines!(ax, traj[1, :], traj[2, :], traj[3, :]; color=:blue, linewidth=0.5)
        return fig, Dynamics.save(fig, "attr-lorenz")
    end

    _show_result(main())
end

# ╔═╡ 6b94ef27-fefc-5760-9959-8f5e5b91386e
md"""
### `ch08_att_rossler.jl`
"""

# ╔═╡ f0efeabd-fb49-527b-829a-a41ab1ce3c33
let
    _FIGURE_TMP_READY
    # Rössler 吸引子：固定步长 Euler 积分（对应 python euler_fixed）
    # 运行（仓库根目录）：julia --project julia/ch08_att_rossler.jl
    # 输出：images/attr-rossler.png


    function main()
        book_theme!()
        traj, = euler_fixed(rossler, [1.0, 1.0, 1.0], (a=0.2, b=0.2, c=6.3),
            0.01, 50000)
        # SVG 抽样以控制文件体积（每隔 5 点取一点）
        idx = 1:5:size(traj, 2)
        fig = Figure(size=(620, 520))
        ax = Axis3(fig[1, 1]; xlabel="x", ylabel="y", zlabel="z", title="Rossler Attractor")
        lines!(ax, traj[1, idx], traj[2, idx], traj[3, idx]; linewidth=0.5)
        return fig, Dynamics.save(fig, "attr-rossler")
    end

    _show_result(main())
end

# ╔═╡ 55b32ca0-ce78-541d-ac6d-f9023596f2e3
md"""
### `ch08_attractor_dimensions.jl`
"""

# ╔═╡ 8aa0c5d9-3d66-5c99-b9a2-8f8a320773c8
let
    _FIGURE_TMP_READY
    # Lorenz 吸引子上的盒维数 D0、信息维数 D1、关联维数 D2
    # 运行（仓库根目录）：julia --project julia/ch08_attractor_dimensions.jl
    # 输出：images/lorenz-dimensions.png


    NAME = "lorenz-dimensions"
    FIGSIZE = (760, 620)
    NTOTAL = 2_000_000 # 积分输出点数
    BURN = 200_000     # 丢弃的瞬态
    NS = [4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64]  # 网格档
    STRIDE_BOX = 4     # 网格计数用密集点，缓解有限样本压低
    STRIDE_CORR = 120  # 两两距离用重度抽稀（Theiler 窗），去掉时间关联
    NPTS_CORR = 15_000
    NR = 64            # 关联积分半径档数
    BLOCK = 48         # 分块行宽
    FITLO = 6e-3       # 关联积分拟合窗口（平台区）
    FITHI = 6e-2

    # ---- 积分 Lorenz，丢弃瞬态，归一化到单位立方体 ----
    function lorenz_raw()
        p = (sigma=10.0, beta=2.667, rho=28.0)
        traj, = solve_traj(lorenz, [0.0, 1.0, 1.05], p, (0.0, 2000.0), NTOTAL)
        X = traj[:, (BURN+1):end]
        lo = vec(minimum(X, dims=2))
        hi = vec(maximum(X, dims=2))
        return (X .- lo) ./ (hi .- lo), lo, hi
    end

    # ---- 第 n 档网格中被占格子的计数 ----
    function box_counts(X::AbstractMatrix, n::Int)
        k = fill(0, n * n * n)
        @inbounds for j in axes(X, 2)
            i1 = min(n, max(1, ceil(Int, n * X[1, j])))
            i2 = min(n, max(1, ceil(Int, n * X[2, j])))
            i3 = min(n, max(1, ceil(Int, n * X[3, j])))
            k[(i1-1)*n*n+(i2-1)*n+i3] += 1
        end
        return filter(>(0), k)
    end

    function box_series(X::AbstractMatrix, ns)
        M = size(X, 2)
        N0 = Int[]
        S = Float64[]
        for n in ns
            c = box_counts(X, n)
            push!(N0, length(c))
            q = c ./ M
            push!(S, -sum(q .* log.(q)))
        end
        return N0, S
    end

    # ---- 关联积分：分块累加直方图，不构造 N^2 距离矩阵 ----
    function correlation_integral(X::AbstractMatrix)
        M = size(X, 2)
        edges = exp10.(range(log10(5e-5), log10(sqrt(3.0)); length=NR))
        counts = fill(0.0, NR - 1)
        @inbounds for i0 in 1:BLOCK:M
            rows = X[:, i0:min(i0+BLOCK-1, M)]
            for j0 in 1:4096:M
                cols = X[:, j0:min(j0+4096, M)]
                for a in axes(rows, 2)
                    a1 = rows[1, a]
                    a2 = rows[2, a]
                    a3 = rows[3, a]
                    for d in axes(cols, 2)
                        dx = a1 - cols[1, d]
                        dy = a2 - cols[2, d]
                        dz = a3 - cols[3, d]
                        r = sqrt(dx * dx + dy * dy + dz * dz)
                        r >= edges[1] || continue
                        k = searchsortedlast(edges, r)
                        1 <= k < NR && (counts[k] += 1)
                    end
                end
            end
        end
        # 有序对全体计入（含 i = j），故 sum(counts) = M^2，C(rmax) = 1
        C = cumsum(counts) ./ float(M * M)
        return view(edges, 2:NR), C
    end

    # ---- 最小二乘直线拟合 ----
    function fit_slope(x, y, m)
        xs = x[m]
        ys = y[m]
        k = length(xs)
        mx = sum(xs) / k
        my = sum(ys) / k
        den = sum((xs .- mx) .^ 2)
        b = sum((xs .- mx) .* (ys .- my)) / den
        resid = ys .- (my .+ b .* (xs .- mx))
        ssr = sum(resid .^ 2)
        return b, sqrt(ssr / (k - 2) / den), 1 - ssr / sum((ys .- my) .^ 2), my - b * mx
    end

    function main()
        book_theme!()
        Xall, lo, hi = lorenz_raw()
        Xbox = Xall[:, 1:STRIDE_BOX:end]
        Xcorr = Xall[:, 1:STRIDE_CORR:end]
        Xcorr = Xcorr[:, 1:min(NPTS_CORR, size(Xcorr, 2))]
        println("网格计数点数 = $(size(Xbox, 2))   两两距离点数 = $(size(Xcorr, 2))")
        println("原始范围 x[$(round(lo[1]; digits=2)), $(round(hi[1]; digits=2))]  " *
            "y[$(round(lo[2]; digits=2)), $(round(hi[2]; digits=2))]  " *
            "z[$(round(lo[3]; digits=2)), $(round(hi[3]; digits=2))]")

        N0, S = box_series(Xbox, NS)
        s10 = S ./ log(10.0)
        lx = log10.(NS)                                   # x = log10(1/ell)
        m0 = [2 <= i <= 10 for i in eachindex(NS)]
        d0, e0, rr0, a0 = fit_slope(lx, log10.(N0), m0)
        d1, e1, rr1, a1 = fit_slope(lx, s10, m0)

        println("\n== 网格计数（点数 $(size(Xbox, 2))）==")
        println("   n       ell        N(ell)     S/ln10")
        for (n, k, s) in zip(NS, N0, s10)
            @printf " %3d  %9.5f  %9d  %9.5f\n" n inv(n) k s
        end
        lofit = NS[first(findall(m0))]
        hifit = NS[last(findall(m0))]
        @printf "\nD0 = %.4f +- %.4f   R2 = %.5f   （拟合 n = %d..%d）\n" d0 e0 rr0 lofit hifit
        @printf "D1 = %.4f +- %.4f   R2 = %.5f\n" d1 e1 rr1

        rmid, C = correlation_integral(Xcorr)
        lr = log10.(rmid)
        lC = log10.(C)
        println("\nC(rmax) = $(round(last(C); digits=4))  （应趋于 1）")
        valid = findall(x -> isfinite(x) && x > -25.0, lC)
        i0, i1 = first(valid), last(valid)
        m2 = [rmid[i] >= FITLO && rmid[i] <= FITHI for i in eachindex(rmid)]
        d2, e2, rr2, a2 = fit_slope(lr, lC, m2)
        println("\n== 关联积分 C(r)，点数 $(size(Xcorr, 2)) ==")
        println("     r          C(r)        局部斜率")
        for i in i0:2:i1
            sl = (i > i0) ? (lC[i] - lC[i-1]) / (lr[i] - lr[i-1]) : NaN
            @printf " %9.6f  %11.4e  %9s\n" rmid[i] C[i] (isnan(sl) ? "-" : string(round(sl; digits=3)))
        end
        @printf "\nD2 = %.4f +- %.4f   R2 = %.5f   （%d 档，r in [%.4g, %.4g]）\n" d2 e2 rr2 sum(m2) rmid[first(findall(m2))] rmid[last(findall(m2))]
        println("\n== D2 对拟合窗口的敏感性 ==")
        println("  窗口 r            档数   D2       R2")
        for (wl, wh) in [(2e-4, 2e-2), (6e-3, 6e-2), (1.5e-2, 1.5e-1), (3e-2, 4e-1)]
            mm = [rmid[i] >= wl && rmid[i] <= wh for i in eachindex(rmid)]
            count(mm) < 4 && continue
            b2, s2, r22, _ = fit_slope(lr, lC, mm)
            @printf "  [%7.4g, %7.4g]  %4d   %.4f   %.5f\n" wl wh count(mm) b2 r22
        end
        println("Kaplan-Yorke 参考值 D_KY = 2.062")
        println("排序核对 D2 <= D1 <= D0 : ", (d2 <= d1 + 1e-9 && d1 <= d0 + 1e-9) ? "成立" : "违反")

        slope = fill(NaN, length(lr))
        for i in (i0+1):i1
            slope[i] = (lC[i] - lC[i-1]) / (lr[i] - lr[i-1])
        end
        ylo = -0.4
        yhi = 3.2
        xfit = LinRange(lr[m2][1], lr[m2][end], 60)

        fig = Figure(size=FIGSIZE)

        ax1 = Axis(fig[1, 1]; title="Lorenz attractor (unit box)", xlabel="x", ylabel="z", aspect=1.15)
        scatter!(ax1, Xall[1, 1:200:end], Xall[3, 1:200:end]; markersize=0.9, color=:gray45, strokewidth=0)
        ylims!(ax1, -0.02, 1.04)
        xlims!(ax1, -0.02, 1.04)

        ax2 = Axis(fig[1, 2]; title="correlation integral", xlabel=L"\log_{10} r", ylabel=L"\log_{10} C(r)")
        lines!(ax2, lr[i0:i1], lC[i0:i1]; color=:black, linewidth=1.4, label=L"C(r)")
        lines!(ax2, xfit, a2 .+ d2 .* xfit; color=:red, linewidth=1.3, label=string("D2 = ", round(d2; digits=3)))
        axislegend(ax2; position=:rb, margin=(6, 6, 6, 6))

        ax3 = Axis(fig[2, 1]; title="box counting vs entropy", xlabel=L"\log_{10}(1/\ell)",
            ylabel=L"\log_{10} N, \; S/\ln 10")
        lines!(ax3, lx, log10.(N0); color=:black, linewidth=1.2, label=L"\log N(\ell)")
        scatter!(ax3, lx, log10.(N0); markersize=5, color=:black, strokewidth=0)
        lines!(ax3, lx, s10; color=:blue, linewidth=1.2, label=L"S(\ell)/\ln 10")
        scatter!(ax3, lx, s10; markersize=5, color=:blue, marker=:utriangle, strokewidth=0)
        xf0 = LinRange(lx[m0][1], lx[m0][end], 40)
        lines!(ax3, xf0, a0 .+ d0 .* xf0; color=:black, linewidth=1.0, linestyle=:dash, label=string("D0 = ", round(d0; digits=3)))
        lines!(ax3, xf0, a1 .+ d1 .* xf0; color=:blue, linewidth=1.0, linestyle=:dash, label=string("D1 = ", round(d1; digits=3)))
        axislegend(ax3; position=:lt, margin=(6, 6, 6, 6))

        ax4 = Axis(fig[2, 2]; title="running slope of C(r)", xlabel=L"\log_{10} r", ylabel=L"D_2^{\mathrm{eff}}(r)")
        lines!(ax4, lr, slope; color=:green, linewidth=1.4, label="local slope")
        lines!(ax4, [log10(FITLO), log10(FITHI)], [d2, d2]; color=:red, linewidth=1.4, linestyle=:dash, label=string(round(d2; digits=3)))
        lines!(ax4, [log10(FITLO), log10(FITLO)], [ylo, yhi]; color=:gray50, linewidth=0.9, linestyle=:dot, label="window")
        lines!(ax4, [log10(FITHI), log10(FITHI)], [ylo, yhi]; color=:gray50, linewidth=0.9, linestyle=:dot)
        ylims!(ax4, ylo, yhi)
        axislegend(ax4; position=:cb, margin=(6, 6, 6, 6))

        Dynamics.save(fig, NAME)
        println("\n已写出 images/$NAME.png")
        return d0, d1, d2
    end

    _show_result(main())
end

# ╔═╡ 5bf069e6-725e-55d4-a88b-4f6723270dec
md"""
### `ch08_bz_relaxation.jl`
"""

# ╔═╡ 5888e75d-5f4c-5339-9eac-a7585d947eda
let
    _FIGURE_TMP_READY
    # BZ 振荡反应（一）：二维约化 Oregonator 的弛豫振荡极限环
    # 运行（仓库根目录）：julia --project julia/ch08_bz_relaxation.jl
    # 输出：images/bz-relaxation.png
    #
    # 模型（正文第 8 章，ɛ₁ = 0.05, q = 0.01, C = 1）：
    #   ɛ₁·dX/dτ = X(1 - X) - (X - q)/(X + q)·C·Z
    #   dZ/dτ = X - Z
    # 两个临界点：原点（鞍点）与 A ≈ (0.1365, 0.1365)（不稳定），轨线奔向闭轨。
    # 左：X-Z 相平面极限环；右：沿环一周的 X(τ)、Z(τ) 时间序列——
    # 快跳与慢滑段直接呈现"弛豫"特征。


    EPS1, Q, C = 0.05, 0.01, 1.0

    function rhs!(du, u, p, t)
        x, z = u
        du[1] = (x * (1 - x) - (x - Q) / (x + Q) * C * z) / EPS1
        du[2] = x - z
        return nothing
    end

    function main()
        book_theme!()
        prob = DE.ODEProblem(rhs!, [0.5, 0.4], (0.0, 40.0), ())
        sol = DE.solve(prob, DE.Tsit5(); reltol=1e-10, abstol=1e-12)
        ts = range(12.0, 40.0; length=4200)       # 密输出一周采样，去掉入轨瞬态
        t = collect(ts)
        xs = [sol(v)[1] for v in ts]
        zs = [sol(v)[2] for v in ts]
        m = trues(length(t))

        fig = Figure(size=(700, 290))
        ax1 = Axis(fig[1, 1]; xlabel="X", ylabel="Z", title="phase plane",
            titlealign=:left, limits=(-0.05, 1.0, -0.04, 0.55))
        lines!(ax1, xs[m], zs[m]; color=:slateblue, linewidth=0.9)
        scatter!(ax1, [0.0, 0.1365], [0.0, 0.1365];
            markersize=7, color=:black, marker=:xcross, strokecolor=:black)
        text!(ax1, [0.05], [0.09]; text=["A"], fontsize=10)

        ax2 = Axis(fig[1, 2]; xlabel="τ", title="X(τ), Z(τ)",
            titlealign=:left, limits=(minimum(t[m]), maximum(t[m]), -0.03, 1.05))
        lines!(ax2, t[m], xs[m]; color=:slateblue, linewidth=1.0, label="X")
        lines!(ax2, t[m], zs[m]; color=:darkorange, linewidth=1.0, label="Z")
        axislegend(ax2; position=(10, 10), framevisible=false)

        return fig, Dynamics.save(fig, "bz-relaxation")
    end

    _show_result(main())
end

# ╔═╡ e5f561f3-d0fb-5bd1-8c15-6c91e17ba24e
md"""
### `ch08_food_chain.jl`
"""

# ╔═╡ d3cfd4d9-2598-5f35-a5c5-eb3163aaeab4
let
    _FIGURE_TMP_READY
    # 三级食物链：时间序列 + 三维相图
    # 运行（仓库根目录）：julia --project julia/ch08_food_chain.jl
    # 输出：images/food-chain.png


    function main()
        book_theme!()
        p = (a1=5.0, a2=0.1, b1=3.0, b2=2.0, d1=0.4, d2=0.01)
        traj, ts = solve_traj(food_chain, [1.0, 0.5, 8.0], p, (0.0, 400.0), 1000)

        fig = Figure(size=(960, 420))
        ax1 = Axis(fig[1, 1]; xlabel="Time", ylabel="Population")
        lines!(ax1, ts, traj[1, :]; label="Plant")
        lines!(ax1, ts, traj[2, :]; label="Herbivoor")
        lines!(ax1, ts, traj[3, :]; label="Carnivoor")
        axislegend(ax1; position=:rt)

        ax2 = Axis3(fig[1, 2]; xlabel="X", ylabel="Y", zlabel="Z")
        lines!(ax2, traj[1, :], traj[2, :], traj[3, :])
        return fig, Dynamics.save(fig, "food-chain")
    end

    _show_result(main())
end

# ╔═╡ 446bee51-5ed1-5473-a8a2-d31180f6fb6b
md"""
### `ch08_lorenz_window.jl`
"""

# ╔═╡ 408fe1e9-71e8-550a-9333-5396f9be9987
let
    _FIGURE_TMP_READY
    # Lorenz 周期窗口的结构判据：截面点数、每周期绕瓣圈数、极大值簇数（正文 08:450）
    # 运行（仓库根目录）：julia --project julia/ch08_lorenz_window.jl
    # 输出：stdout（无配图）
    #
    # 习题问 ρ ≈ 99.96 处"每周期绕三个叶瓣"的那条环。可用判据有两条：
    #   1) 截面点数：x 上穿 0 时记录 y，聚簇后数相异点 → Poincaré 映射的周期；
    #   2) 绕瓣圈数：z 的局部极大点数 / 周期数 → 分岔图上"周期 3"一说的计数口径。
    # 常见的第三条"在时间序列上数几条带"不可靠：x 的极大值在两条周期 2 环上都几乎重合
    # （成 1 簇），数不出倍周期结构，故此处不再列。
    # 结论：ρ = 100.0 是每周期绕 3 瓣的那条（截面 1 点、T ≈ 1.098）；ρ = 99.96 已把它
    # 倍周期一次（截面 2 点、每周期 6 瓣、T ≈ 2.197）。判据固化在 test/baselines/ch08.jl。


    SIGMA = 10.0
    DT = 0.002
    T_END = 3000.0
    DISCARD = 2000.0

    function window(rho; beta=8 / 3, u0=[0.5, 1.0, 1.0])
        traj, ts = solve_traj(lorenz, u0, (sigma=SIGMA, beta=beta, rho=rho),
            (0.0, T_END), round(Int, T_END / DT) + 1)
        tc, yc = crossings(ts, traj[1, :], traj[2, :], 0.0)
        keep = tc .> DISCARD
        tk, s = tc[keep], yc[keep]
        cl = cluster_means(s)
        nper = length(s) / max(length(cl), 1)
        zm, _ = local_maxima(ts, traj[3, :])
        (n=length(s), p=section_period(s; tol=1e-3), m=length(cl),
            laps=round(Int, count(t -> t > DISCARD, zm) / nper),
            T=round((tk[end] - tk[1]) / nper; digits=4), vals=cl)
    end

    function main()
        println("Lorenz 窗口细扫（σ = 10, β = 8/3, dt = $DT, t_end = $T_END, discard = $DISCARD, 初值 (0.5,1,1)）\n")
        @printf("%8s %8s %6s %6s %8s %8s  %s\n", "ρ", "截面点", "时移 p", "截面簇", "圈/周期", "T", "截面簇值")
        for rho in (99.0, 99.5, 99.8, 99.9, 99.94, 99.96, 99.98, 100.0, 100.2, 100.4, 100.6)
            r = window(rho)
            vals = join((@sprintf("%.4f", c) for c in first(r.vals, min(4, length(r.vals)))), " ")
            if r.p == 0
                @printf("%8.2f %8d %6d %6d %8s %8s  %s …（无重复 → 非周期）\n",
                    rho, r.n, r.p, r.m, "—", "—", vals)
            else
                @printf("%8.2f %8d %6d %6d %8d %8.4f  %s\n", rho, r.n, r.p, r.m, r.laps, r.T, vals)
            end
        end

        println("\n习题 08:450 的两条判据对照：")
        for rho in (100.0, 99.96)
            r = window(rho)
            @printf("  ρ = %.2f：截面 %d 点（p = %d），每周期绕瓣 %d 圈，T ≈ %.4f\n",
                rho, r.m, r.p, r.laps, r.T)
        end

        println("\nβ 约定对窗口边界的影响（同一 ρ 网格，圈/周期与簇数）：")
        for beta in (8 / 3, 2.667)
            print("  β = $(round(beta; digits = 4))：")
            for rho in (99.92, 99.94, 99.96, 99.98)
                r = window(rho; beta=beta)
                @printf("ρ=%.2f→%d点/%d圈  ", rho, r.m, r.laps)
            end
            println()
        end

        println("\n多稳共存：ρ = 99.96 处两条周期 2 环，落点取决于初值")
        for u0 in ([0.5, 1.0, 1.0], [1.0, 1.0, 1.0], [1.0, 1.0, 10.0])
            r = window(99.96; u0=u0)
            @printf("  初值 %-16s → 截面 %d 点，圈/周期 %d，T ≈ %.4f，簇值 %s\n",
                string(u0), r.m, r.laps, r.T, join((@sprintf("%.4f", c) for c in r.vals), " "))
        end
    end

    _show_result(main())
end

# ╔═╡ 7f65f1b6-d2da-5e8b-a593-4fcd5bc62bb5
md"""
### `ch08_osl_bz.jl`
"""

# ╔═╡ 086f9af3-b57e-5fb1-b64c-428b22b2b701
let
    _FIGURE_TMP_READY
    # Belousov–Zhabotinsky：二维约化 Oregonator 的 X–Z 相平面（方向场 + 极限环）
    # 黑白线稿、全框外 tick、次刻度、
    # 均匀短箭头方向场、粗黑闭轨（D 形：左缘快跳近竖直、上下支慢漂近水平）。
    # 系统：dX/dτ = (X(1−X) − Z(X−q)/(X+q))/ɛ₁，dZ/dτ = X − Z，ɛ₁=0.05, q=0.01。
    # 闭轨范围数值校验：X ∈ [0.011, 0.778]，Z ∈ [0.048, 0.332]，与原图逐项吻合。
    # 运行（仓库根目录）：julia --project julia/ch08_osl_bz.jl
    # 输出：images/reaction-bz.png


    EPS1 = 0.05
    QQ = 0.01
    DT = 0.002

    function bz2(u)
        X, Z = u
        [((X * (1 - X) - Z * (X - QQ) / (X + QQ)) / EPS1), (X - Z)]
    end

    function rk4(u0, steps)
        pts = [collect(float.(u0))]
        u = collect(float.(u0))
        for _ in 1:steps
            k1 = bz2(u)
            k2 = bz2(u .+ DT / 2 * k1)
            k3 = bz2(u .+ DT / 2 * k2)
            k4 = bz2(u .+ DT * k3)
            u = u .+ DT / 6 * (k1 .+ 2k2 .+ 2k3 .+ k4)
            push!(pts, u)
        end
        return pts
    end

    function main()
        fig = Figure(size=(480, 620))
        ax = Axis(fig[1, 1];
            limits=(0, 1.06, 0, 0.56),
            xlabel="X", ylabel="Z",
            xticks=0:0.2:1, yticks=0.1:0.1:0.5,
            xminorticks=5, yminorticks=5,
            xticksize=6, yticksize=6,
            xtickalign=-1, ytickalign=-1,
            xminorticksize=3.5, yminorticksize=3.5,
            xminortickalign=-1, yminortickalign=-1,
            xticklabelsize=16, yticklabelsize=16,
            xlabelsize=19, ylabelsize=19,
            spinewidth=1.0)

        # 方向场：归一短箭头网格
        gx = range(0.03, 1.05; length=17)
        gz = range(0.015, 0.55; length=19)
        dirs = [
            let (a, b) = bz2((x, z))
                n = max(hypot(a, b), 1e-9)
                Point2f(0.021a / n, 0.021b / n)
            end for x in gx, z in gz
        ]
        arrows2d!(ax, [Point2f(x, z) for x in gx, z in gz], dirs;
            color=:black, shaftcolor=:black, shaftwidth=0.5,
            tipwidth=3.375, tiplength=3.375)

        # 极限环：先跑 45 时间单位瞬态收敛，再记录尾段整周闭轨
        pts = rk4((0.7, 0.2), 30000)
        tail = pts[22500:end]
        Xs = [p[1] for p in tail]
        Zs = [p[2] for p in tail]
        lines!(ax, Xs, Zs; color=:black, linewidth=2.6)

        out = Dynamics.save(fig, "reaction-bz")
        @show minimum(Xs) maximum(Xs)
        @show minimum(Zs) maximum(Zs)
        println("图已保存：", out)
    end

    _show_result(main())
end

# ╔═╡ 53fcd85c-5a5d-4ac5-a273-006e3e05eee0
md"""
### Lorenz 吸引子（时间着色，`pop.ipynb`）
"""

# ╔═╡ f9eb6481-f1bd-437d-8f6b-463f1bd27b7f
let
    _FIGURE_TMP_READY
    # Lorenz 吸引子三维轨迹，按时间做 winter 渐变着色
    # 转写自 pop.ipynb「吸引子」；输出：images/attr-lorenz2.png

    function create_lorenz_gradient_plot()
        p = (sigma=10.0, beta=2.667, rho=28.0)
        traj, _ = solve_traj(lorenz, [0.0, 1.0, 1.05], p, (0.0, 100.0), 10000)
        x, y, z = traj[1, :], traj[2, :], traj[3, :]

        # 透明背景：Figure 与 Axis3 均不绘制背景色块
        fig = Figure(size=(400, 400); backgroundcolor=:transparent, figure_padding=0)
        ax = Axis3(fig[1, 1]; title=_ZH ? "Lorenz 吸引子" : "Lorenz attractor",
            backgroundcolor=:transparent,
            xlabel="X Axis", ylabel="Y Axis", zlabel="Z Axis",
            azimuth=-0.3π, elevation=0.3)
        hidedecorations!(ax)
        hidespines!(ax)
        lines!(ax, x, y, z; color=range(0, 1; length=length(x)),
            colormap=:winter, alpha=0.4, linewidth=1.0)
        return fig, ax
    end

    # 按透明像素的实际内容范围裁剪 SVG 视框，去掉四周留白
    function crop_svg_whitespace!(path, fig; pad::Int=6)
        fig_buf = Makie.colorbuffer(fig; px_per_unit=1)
        H, W = size(fig_buf)  # 行 = y，列 = x
        xm0, xm1, ym0, ym1 = W, 1, H, 1
        for x in 1:W, y in 1:H
            if (reinterpret(UInt32, fig_buf[y, x]) >> 24) > 5  # alpha > ~0.02
                xm0 = min(xm0, x)
                xm1 = max(xm1, x)
                ym0 = min(ym0, y)
                ym1 = max(ym1, y)
            end
        end
        x0 = max(0, xm0 - 1 - pad)
        y0 = max(0, ym0 - 1 - pad)
        x1 = min(W, xm1 + pad)
        y1 = min(H, ym1 + pad)
        s = read(path, String)
        s = replace(s,
            r"width=\"\d+\" height=\"\d+\" viewBox=\"0 0 \d+ \d+\"" => "width=\"$(x1 - x0)\" height=\"$(y1 - y0)\" viewBox=\"$x0 $y0 $(x1 - x0) $(y1 - y0)\"";
            count=1)
        write(path, s)
        return path
    end

    function main()
        book_theme!()
        fig, _ = create_lorenz_gradient_plot()
        path = _save_png(fig, "attr-lorenz2.png")
        out = crop_svg_whitespace!(path, fig)
        return fig, out
    end

    _show_result(main())
end

# ╔═╡ 16f7f5f5-199f-4f40-8e4c-37e3a62c2803
md"""
## 交互小节：吸引子与混沌

迁移自 `math_05_attractors.jl`，保留原有交互控件。
"""

# ╔═╡ a88ff8ba-c608-44b6-ad73-087d111a038a
begin
    using PlutoUI
    using PlutoUI: Button, Slider
end


# ╔═╡ 4bcfc64d-a032-4395-bf4c-debbd93e1797
md"### Lorenz System"

# ╔═╡ 74b9cb8b-a582-4594-95a6-a4274d3a9f70
md"Source: [Wikipedia Article on Lorenz System](https://en.wikipedia.org/wiki/Lorenz_system)"

# ╔═╡ f0e905a2-00da-4ca0-9aa6-30e6cbf7606a
md"[Lorenz, Edward Norton (1963). \"Deterministic Nonperiodic Flow\". Journal of the Atmospheric Sciences.](https://journals.ametsoc.org/view/journals/atsc/20/2/1520-0469_1963_020_0130_dnf_2_0_co_2.xml)"

# ╔═╡ 3b4d1910-7a02-4af5-93e5-838ab1910d43
md"[Harris, William (2014). \"How Chaos Theory Works\". Updated 2020. HowStuffWorks.com.](https://science.howstuffworks.com/math-concepts/chaos-theory4.htm)"

# ╔═╡ 9fb581bf-1a5d-4103-add4-f88c3a676050
md"#### Describe Problem"

# ╔═╡ 7386c9c6-1116-47e3-be8d-c64e44835864
md"##### System of First Order Ordinary Differential Equations"

# ╔═╡ a43815b9-1c96-4633-acd3-98c6ef285831
md"###### Lorenz System"

# ╔═╡ 18e52be0-d098-4d38-a76e-3d369215bede
md"$\begin{align}
\frac{dx}{dt} &= σ(y - x) \\
\frac{dy}{dt} &= x(ρ - z) - y \\
\frac{dz}{dt} &= xy - β z
\end{align}$"

# ╔═╡ ab2626f4-f471-4444-ba14-520a86e04e84
md"\"The equations relate the properties of a two-dimensional fluid layer uniformly warmed from below and cooled from above. In particular, the equations describe the rate of change of three quantities with respect to time.\" -- Wikipedia"

# ╔═╡ 77db595d-bc12-4bb7-9feb-279f0ad90029
md"\"In these equations $x$ is proportional to the intensity of the convective motion, while $y$ is proportional to the temperature difference between the ascending and descending currents...The variable $z$ is proportional to the distortion of the vertical temperature profile from linearity...\" -- Lorenz (1963)"

# ╔═╡ 3abc4740-ef64-4721-8cfa-968004a9124d
md"\"...where $σ$ represents the ratio of fluid viscosity to thermal conductivity, $ρ$ represents the difference in temperature between the top and bottom of the system and $β$ is the ratio of box width to box height.\" -- Harris (2014, 2020)"

# ╔═╡ aabb12ad-11df-4ec5-810d-0ee1a454ff0c
md"###### DifferentialEquations.jl"

# ╔═╡ 9c8572d3-91b5-4ddc-af51-5c8bc843617e
md"$f(du, u, p, t) =
\begin{cases}
du[1] = p[1] (u[2] - u[1]) \\
du[2] = u[1] (p[2] - u[3]) - u[2] \\
du[3] = u[1] u[2] - p[3] u[3]
\end{cases}$"

# ╔═╡ 409c5d71-fb37-496c-8656-254b5bff9b22
md"#### Define Julia Function"

# ╔═╡ 5343f767-3bfd-4936-949b-319e9c2561bc
function lorenz_ode(du, u, p, t)
    x, y, z = u
    σ, ρ, β = p
    du[1] = dx = σ * (y - x)
    du[2] = dy = x * (ρ - z) - y
    du[3] = dz = x * y - β * z
end

# ╔═╡ d5d148b2-a2a4-4e92-a207-777b7498ac7d
md"#### Assign Variables"

# ╔═╡ b669e1a9-d1bd-4b36-8ab3-a423b988f872
md"##### u: Unknown Functions x, y and z"

# ╔═╡ aca173a2-0bee-4c02-a75e-64e34aba4b73
md"##### p: Parameters σ, ρ and β"

# ╔═╡ de2fa07f-454e-4da0-82cb-095f062c0210
md"##### t: Time"

# ╔═╡ 9b061e75-00d0-4bd6-b667-8463c1003f1f
lt_begin = 0.0

# ╔═╡ 92596dd5-f0c4-4570-b8f8-66077b3c9135
lt_end = 100.0

# ╔═╡ 0fc9c039-7ce8-466d-bd12-473367e8e7d2
ltspan = (lt_begin, lt_end)

# ╔═╡ 3f4189b6-f5c0-4c4a-be3f-be905e2f1700
md"#### Define System of First Order ODEs Problem"

# ╔═╡ 5016ed57-8379-4276-b945-d4cbbf8fe08c
md"#### Solve Problem"

# ╔═╡ 8c521653-4b31-4b57-b174-fb81eaef6f06
md"#### Prep for Plotting"

# ╔═╡ 406bffc5-5e0c-4963-87fa-58bddffd1a38
md"##### Break Out $t$"

# ╔═╡ 09e89adb-9851-4588-87e8-2fbc0963483e
md"##### Break Out $u$"

# ╔═╡ 58686bfe-5943-4074-9468-8aef6afb31cf
md"#### Plot Solution"

# ╔═╡ 49f060ae-8858-4da5-8629-262a0b37b010
md"##### $u$ with Respect to Time Plots"

# ╔═╡ 881c99e1-03a6-4efd-bba0-e85407888d21
md"##### 2-Dimensional Phase Space Plots"

# ╔═╡ 44376931-ee58-4a7a-abcc-5f8d4cf42739
md"##### 3-Dimensional Phase Space Plot"

# ╔═╡ 99b9718b-1186-4a4c-bc2a-3691c4332144
md"###### Control Panel"

# ╔═╡ db9cccec-6a62-45bb-bd74-99c2b356da6b
@bind reset Button("Reset")

# ╔═╡ 8a808bf7-8f0e-4dd2-a8d1-522cfca2c075
begin
    reset
    md"""
    Initial ||
    x: $(@bind lx_begin NumberField(0:1, default = 0)) ||
    y: $(@bind ly_begin NumberField(0:1, default = 1)) ||
    z: $(@bind lz_begin NumberField(0:1, default = 0))
    """
end

# ╔═╡ af3877cc-f038-4fdc-ac6a-ee93a6d0e0dd
lu_begin = [lx_begin, ly_begin, lz_begin]

# ╔═╡ 9fe11fd7-7956-46d7-bda5-2b338478487d
begin
    reset
    md"""
    Parameters ||
    σ: $(@bind lσ Scrubbable(0.0:0.1:20.0, default = 10.0)) |
    ρ: $(@bind lρ Scrubbable(0.0:0.1:50.0, default = 28.0)) |
    β: $(@bind lβ Scrubbable(0.00:0.01:5.00, default = 8/3, format = ".2f"))
    """
end

# ╔═╡ c7543a83-6989-4ab8-b48c-dabd57d8dc40
lp = [lσ, lρ, lβ]

# ╔═╡ ea0e26ad-ea66-4966-98ad-0ab925f0e046
lprob = ODEProblem(lorenz_ode, lu_begin, ltspan, lp)

# ╔═╡ ead343bb-95b6-478c-88c6-5df93dbd4df4
soll = solve(lprob, reltol=1e-8, abstol=1e-8)

# ╔═╡ ed6dfd04-d680-47ad-8fb0-3180081fc6af
soll.t

# ╔═╡ 9b88ffb8-86bb-4824-a18a-ff8f5a898a2a
n = length(soll.t)

# ╔═╡ e8ad6ead-c958-4bfc-9b90-f465241c57b1
begin
    reset
    md"Index: $(@bind idx Slider(1:n; default=n, show_value=true))"
end

# ╔═╡ e4edcc4c-d162-4d2b-904b-06a4c6bac9cd
t = @view soll.t[1:idx]

# ╔═╡ a2d9439a-3853-40c0-a246-2a9aaf5b9d45
time = t[idx]

# ╔═╡ 6d1fb039-19a8-4d8a-b2cc-3e3c4dd2b442
soll.u

# ╔═╡ ac51e7d6-bb72-486a-b605-a0448a286a5f
u = @view soll.u[1:idx]

# ╔═╡ 342bf01d-0d12-4044-a889-2c1ccea44d18
soll_u_matrix = reduce(hcat, u)'

# ╔═╡ ba9fe9e5-bb0e-4560-91f2-eaaa97916e8f
x = soll_u_matrix[:, 1]

# ╔═╡ ef615678-4457-4a4d-ac19-9c5b97671ec3
convection = x[idx]

# ╔═╡ 0dc24a16-0973-4e9d-a0c8-c1d896c0ff2c
begin
    figx = Figure()

    axx = Axis(figx[1, 1],
        title="Lorenz System (Convection)",
        xlabel="t",
        ylabel="Convection (x)")

    lines!(axx, t, x, linewidth=2)

    figx
end

# ╔═╡ 11b0a38b-4cb9-4943-aeee-a2b580263d64
y = soll_u_matrix[:, 2]

# ╔═╡ e0155b8a-c34b-4d9c-a363-fe2ff806a003
horizontal = y[idx]

# ╔═╡ 664e319f-b096-4a9c-a17b-307494b58c36
begin
    figy = Figure()

    axy = Axis(figy[1, 1],
        title="Lorenz System (Horizontal)",
        xlabel="t",
        ylabel="Horizontal (y)")

    lines!(axy, t, y, linewidth=2)

    figy
end

# ╔═╡ 30b8eac0-5e62-4c06-8312-27d9b1f538f9
begin
    figxy = Figure()

    axxy = Axis(figxy[1, 1],
        title="Lorenz Attractor (Phase Space x y)",
        xlabel="Convection (x)",
        ylabel="Horizontal (y)")

    lines!(axxy, x, y, linewidth=2)

    figxy
end

# ╔═╡ e86dd34f-8a2c-4c35-90af-37efe1309269
z = soll_u_matrix[:, 3]

# ╔═╡ 18a5ef48-f4c4-4740-a944-e98ce11426cd
vertical = z[idx]

# ╔═╡ c2c14ea2-4065-4bfc-9ae9-3534f59bad4b
begin
    figz = Figure()

    axz = Axis(figz[1, 1],
        title="Lorenz System (Vertical)",
        xlabel="t",
        ylabel="Vertical (z)")

    lines!(axz, t, z, linewidth=2)

    figz
end

# ╔═╡ 325786d4-a047-4790-9b5f-7bfa30210b97
begin
    figxz = Figure()

    axxz = Axis(figxz[1, 1],
        title="Lorenz Attractor (Phase Space x z)",
        xlabel="Convection (x)",
        ylabel="Vertical (z)")

    lines!(axxz, x, z, linewidth=2)

    figxz
end

# ╔═╡ 5e7c96fd-2ee4-4ec2-9a59-f2a79346093d
begin
    figyz = Figure()

    axyz = Axis(figyz[1, 1],
        title="Lorenz Attractor (Phase Space y z)",
        xlabel="Horizontal (y)",
        ylabel="Vertical (z)")

    lines!(axyz, y, z, linewidth=2)

    figyz
end

# ╔═╡ b4068557-c20e-4a26-bff7-1f2c79e6f131
begin
    figxyz = Figure()

    axxyz = Axis3(figxyz[1, 1],
        title="Lorenz Attractor (Phase Space x y z)\n\n",
        xlabel="Convection (x)",
        ylabel="Horizontal (y)",
        zlabel="Vertical (z)",
        azimuth=-0.2π)

    lines!(axxyz, x, y, z, linewidth=2)
    scatter!(axxyz, convection, horizontal, vertical, color=:red, markersize=2)
    figxyz
end

# ╔═╡ 2e80f25b-e2bb-41a4-a2af-f2639a01d7d0
begin
    figl = Figure()

    axl = Axis(figl[1, 1],
        title="Lorenz System",
        xlabel="t",
        ylabel="u")

    labels2 = ["Convection (x)" "Horizontal (y)" "Vertical (z)"]

    for (col, label) in enumerate(labels2)
        lines!(axl, t, soll_u_matrix[:, col], linewidth=2, label=label)
    end

    figl
end

# ╔═╡ 183fdc11-83f2-430b-b3b4-5aade3aff940
md"""
Time (t): $(round(time; digits = 2)) |
Convection (x): $(round(convection; digits = 2)) |
Horizontal (y): $(round(horizontal; digits = 2)) |
Vertical (z): $(round(vertical; digits = 2))
"""

# ╔═╡ Cell order:
# ╔═╡ 3e081888-2256-5448-b17a-52ad133282d2
# ╔═╡ 26f9221b-b884-5243-b357-b7b9a4a1ca8b
# ╔═╡ 9df41b5f-4a60-5a6b-964d-4ae151142571
# ╔═╡ 44d9c261-e2a4-5cc1-b563-3b2f399be961
# ╔═╡ 74a61816-8fbd-5f92-bc29-d8befc7f5058
# ╔═╡ 32ec3fe2-2c59-56de-9382-4fa9f78fb587
# ╔═╡ b5ef85c5-4fcd-5bcb-9ffd-b6b602c61656
# ╔═╡ 414f3a9f-906a-5297-a010-1a90aa9e928e
# ╔═╡ fcb5b834-ba9b-5a48-a725-5cc5ddf7a7ac
# ╔═╡ 1278ff35-7c69-5e60-a715-19302f9e32e3
# ╔═╡ 6b94ef27-fefc-5760-9959-8f5e5b91386e
# ╔═╡ f0efeabd-fb49-527b-829a-a41ab1ce3c33
# ╔═╡ 55b32ca0-ce78-541d-ac6d-f9023596f2e3
# ╔═╡ 8aa0c5d9-3d66-5c99-b9a2-8f8a320773c8
# ╔═╡ 5bf069e6-725e-55d4-a88b-4f6723270dec
# ╔═╡ 5888e75d-5f4c-5339-9eac-a7585d947eda
# ╔═╡ e5f561f3-d0fb-5bd1-8c15-6c91e17ba24e
# ╔═╡ d3cfd4d9-2598-5f35-a5c5-eb3163aaeab4
# ╔═╡ 446bee51-5ed1-5473-a8a2-d31180f6fb6b
# ╔═╡ 408fe1e9-71e8-550a-9333-5396f9be9987
# ╔═╡ 7f65f1b6-d2da-5e8b-a593-4fcd5bc62bb5
# ╔═╡ 086f9af3-b57e-5fb1-b64c-428b22b2b701
# ╔═╡ 53fcd85c-5a5d-4ac5-a273-006e3e05eee0
# ╔═╡ f9eb6481-f1bd-437d-8f6b-463f1bd27b7f
# ╔═╡ 16f7f5f5-199f-4f40-8e4c-37e3a62c2803
# ╔═╡ a88ff8ba-c608-44b6-ad73-087d111a038a
# ╔═╡ 4bcfc64d-a032-4395-bf4c-debbd93e1797
# ╔═╡ 74b9cb8b-a582-4594-95a6-a4274d3a9f70
# ╔═╡ f0e905a2-00da-4ca0-9aa6-30e6cbf7606a
# ╔═╡ 3b4d1910-7a02-4af5-93e5-838ab1910d43
# ╔═╡ 9fb581bf-1a5d-4103-add4-f88c3a676050
# ╔═╡ 7386c9c6-1116-47e3-be8d-c64e44835864
# ╔═╡ a43815b9-1c96-4633-acd3-98c6ef285831
# ╔═╡ 18e52be0-d098-4d38-a76e-3d369215bede
# ╔═╡ ab2626f4-f471-4444-ba14-520a86e04e84
# ╔═╡ 77db595d-bc12-4bb7-9feb-279f0ad90029
# ╔═╡ 3abc4740-ef64-4721-8cfa-968004a9124d
# ╔═╡ aabb12ad-11df-4ec5-810d-0ee1a454ff0c
# ╔═╡ 9c8572d3-91b5-4ddc-af51-5c8bc843617e
# ╔═╡ 409c5d71-fb37-496c-8656-254b5bff9b22
# ╔═╡ 5343f767-3bfd-4936-949b-319e9c2561bc
# ╔═╡ d5d148b2-a2a4-4e92-a207-777b7498ac7d
# ╔═╡ b669e1a9-d1bd-4b36-8ab3-a423b988f872
# ╔═╡ aca173a2-0bee-4c02-a75e-64e34aba4b73
# ╔═╡ de2fa07f-454e-4da0-82cb-095f062c0210
# ╔═╡ 9b061e75-00d0-4bd6-b667-8463c1003f1f
# ╔═╡ 92596dd5-f0c4-4570-b8f8-66077b3c9135
# ╔═╡ 0fc9c039-7ce8-466d-bd12-473367e8e7d2
# ╔═╡ 3f4189b6-f5c0-4c4a-be3f-be905e2f1700
# ╔═╡ 5016ed57-8379-4276-b945-d4cbbf8fe08c
# ╔═╡ 8c521653-4b31-4b57-b174-fb81eaef6f06
# ╔═╡ 406bffc5-5e0c-4963-87fa-58bddffd1a38
# ╔═╡ 09e89adb-9851-4588-87e8-2fbc0963483e
# ╔═╡ 58686bfe-5943-4074-9468-8aef6afb31cf
# ╔═╡ 49f060ae-8858-4da5-8629-262a0b37b010
# ╔═╡ 881c99e1-03a6-4efd-bba0-e85407888d21
# ╔═╡ 44376931-ee58-4a7a-abcc-5f8d4cf42739
# ╔═╡ 99b9718b-1186-4a4c-bc2a-3691c4332144
# ╔═╡ db9cccec-6a62-45bb-bd74-99c2b356da6b
# ╔═╡ 8a808bf7-8f0e-4dd2-a8d1-522cfca2c075
# ╔═╡ af3877cc-f038-4fdc-ac6a-ee93a6d0e0dd
# ╔═╡ 9fe11fd7-7956-46d7-bda5-2b338478487d
# ╔═╡ c7543a83-6989-4ab8-b48c-dabd57d8dc40
# ╔═╡ ea0e26ad-ea66-4966-98ad-0ab925f0e046
# ╔═╡ ead343bb-95b6-478c-88c6-5df93dbd4df4
# ╔═╡ ed6dfd04-d680-47ad-8fb0-3180081fc6af
# ╔═╡ 9b88ffb8-86bb-4824-a18a-ff8f5a898a2a
# ╔═╡ e8ad6ead-c958-4bfc-9b90-f465241c57b1
# ╔═╡ e4edcc4c-d162-4d2b-904b-06a4c6bac9cd
# ╔═╡ a2d9439a-3853-40c0-a246-2a9aaf5b9d45
# ╔═╡ 6d1fb039-19a8-4d8a-b2cc-3e3c4dd2b442
# ╔═╡ ac51e7d6-bb72-486a-b605-a0448a286a5f
# ╔═╡ 342bf01d-0d12-4044-a889-2c1ccea44d18
# ╔═╡ ba9fe9e5-bb0e-4560-91f2-eaaa97916e8f
# ╔═╡ ef615678-4457-4a4d-ac19-9c5b97671ec3
# ╔═╡ 0dc24a16-0973-4e9d-a0c8-c1d896c0ff2c
# ╔═╡ 11b0a38b-4cb9-4943-aeee-a2b580263d64
# ╔═╡ e0155b8a-c34b-4d9c-a363-fe2ff806a003
# ╔═╡ 664e319f-b096-4a9c-a17b-307494b58c36
# ╔═╡ 30b8eac0-5e62-4c06-8312-27d9b1f538f9
# ╔═╡ e86dd34f-8a2c-4c35-90af-37efe1309269
# ╔═╡ 18a5ef48-f4c4-4740-a944-e98ce11426cd
# ╔═╡ c2c14ea2-4065-4bfc-9ae9-3534f59bad4b
# ╔═╡ 325786d4-a047-4790-9b5f-7bfa30210b97
# ╔═╡ 5e7c96fd-2ee4-4ec2-9a59-f2a79346093d
# ╔═╡ b4068557-c20e-4a26-bff7-1f2c79e6f131
# ╔═╡ 2e80f25b-e2bb-41a4-a2af-f2639a01d7d0
# ╔═╡ 183fdc11-83f2-430b-b3b4-5aade3aff940
