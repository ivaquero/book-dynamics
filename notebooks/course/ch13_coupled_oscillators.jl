### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 13
#> section = 1
#> order = 13
#> title = "第 13 章 二元振荡器"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ 6ff8aa68-f3c3-51fe-8013-279b2c3fa1ff
md"""
# 第 13 章 二元振荡器

对应 Typst 源文件：`13-二元振荡器.typ`。

代码来源：`julia/ch13/ch13_*.jl`（共 5 个脚本）。
"""

# ╔═╡ 7fd05be5-65d4-549f-bf7c-b228cb980b4b
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 80ee560e-dd2b-5c68-ab0f-f959ffdd3ad0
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

# ╔═╡ 5032cd1a-a927-5029-9309-8edaf882e109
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

# ╔═╡ e44527b8-7397-5826-b537-0e2dabd8d0cc
md"""
### `ch13_fhn.jl`
"""

# ╔═╡ 8b1c7eac-63c4-54a0-8f9f-d619b6996bda
let
    _FIGURE_TMP_READY
    # 第 13 章：FHN 神经元对短脉冲电流的响应（0.01 与 0.03）
    # 运行（仓库根目录）：julia --project julia/ch13/ch13_fhn.jl
    # 输出：images/fhn-pulse.png


    function run_fhn(start, stop, recover; h=0.01, n=400)
        f = pulsed_FHN(start, stop, recover)
        traj, times = euler_fixed(f, [0.0, 0.0], NamedTuple(), h, n)
        i_ext = [start <= t <= stop ? recover : 0.0 for t in times]
        return traj[1, :], i_ext, times
    end

    function panel!(fig, pos, recover; start=1.0, stop=1.2)
        v, i_ext, times = run_fhn(start, stop, recover)
        ax = Axis(fig[pos...]; xlabel="t", limits=(nothing, nothing, -0.35, 1.0),
            title="I_ext = $recover from 1 to 1.20s")
        lines!(ax, times, v; label="neuron")
        lines!(ax, times, i_ext; color=:red, label="power surge")
        axislegend(ax; position=:lt)
        return ax
    end

    function main()
        book_theme!()
        fig = Figure(size=(700, 320))
        panel!(fig, (1, 1), 0.01)
        panel!(fig, (1, 2), 0.03)
        fig, Dynamics.save(fig, "fhn-pulse")
    end

    _show_result(main())
end

# ╔═╡ 4b4ab1a5-9c17-5788-ab47-bce07f420f7a
md"""
### `ch13_fhn2.jl`
"""

# ╔═╡ 8cdc7f05-c367-5fa8-ad49-8ff6e867f9f3
let
    _FIGURE_TMP_READY
    # 第 13 章：恒定外加电流下的 FHN 神经元（0.01 与 0.2）
    # 运行（仓库根目录）：julia --project julia/ch13/ch13_fhn2.jl
    # 输出：images/fhn-constant.png


    function run_fhn(I; h=0.01, n=400)
        p = (I_ext=I, a=0.1, gamma=1.0, epsilon=0.01)
        traj, times = euler_fixed(FHN, [0.0, 0.0], p, h, n)
        return traj[1, :], fill(Float64(I), n), times
    end

    function panel!(fig, pos, I)
        v, i_ext, times = run_fhn(I)
        ax = Axis(fig[pos...]; xlabel="t", limits=(nothing, nothing, -0.35, 1.0),
            title="constant I_ext = $I")
        lines!(ax, times, v; label="neuron")
        lines!(ax, times, i_ext; color=:red, label="flow")
        axislegend(ax; position=:lt)
        return ax
    end

    function main()
        book_theme!()
        fig = Figure(size=(700, 320))
        panel!(fig, (1, 1), 0.01)
        panel!(fig, (1, 2), 0.2)
        fig, Dynamics.save(fig, "fhn-constant")
    end

    _show_result(main())
end

# ╔═╡ 2a21dc69-2cc4-5988-8459-c1a0415fdc32
md"""
### `ch13_fhn_coupled.jl`
"""

# ╔═╡ 70e00376-c0ed-569a-8c12-a442965fd4cb
let
    _FIGURE_TMP_READY
    # 第 13 章：两个电阻耦合的 FHN 神经元，短脉冲只加在第一个上
    # 运行（仓库根目录）：julia --project julia/ch13/ch13_fhn_coupled.jl
    # 输出：images/fhn-coupled.png


    function main()
        book_theme!()
        h = 0.01
        n = 400
        f = pulsed_FHN_coupled(1.0, 1.2, 0.025)
        traj, times = euler_fixed(f, [0.0, 0.0, 0.0, 0.0], NamedTuple(), h, n)
        i_ext = [1.0 <= t <= 1.2 ? 0.025 : 0.0 for t in times]

        fig = Figure(size=(600, 330))
        ax = Axis(fig[1, 1]; xlabel="t", limits=(nothing, nothing, -0.35, 1.0), title="2 connected neurons")
        lines!(ax, times, traj[1, :]; label="neuron 1")
        lines!(ax, times, traj[3, :]; label="neuron 2")
        lines!(ax, times, i_ext; label="power surge")
        axislegend(ax; position=:lt)

        fig, Dynamics.save(fig, "fhn-coupled")
    end

    _show_result(main())
end

# ╔═╡ de6ddad6-3cc2-5f93-b64c-fc03b04f467b
md"""
### `ch13_fhn_lim.jl`
"""

# ╔═╡ b1b9f0a4-93b2-5dfa-9a88-9da534bf543e
let
    _FIGURE_TMP_READY
    # 第 13 章：FHN 极限环与两条零倾斜线
    # 运行（仓库根目录）：julia --project julia/ch13/ch13_fhn_lim.jl
    # 输出：images/fhn-phase.png
    # RK4 用细步长积分后抽样，避免 ε=0.01 快尺度下的数值失稳。


    function main()
        book_theme!()
        p = (theta=0.14, omega=0.112, gamma=2.54, epsilon=0.01)
        traj, = solve_traj(fhn_lim_derivatives, [0.5, 0.09], p, (0.0, 100.0), 50000)
        u = traj[1, 1:50:end]
        v = traj[2, 1:50:end]

        fig = Figure(size=(520, 380))
        ax = Axis(fig[1, 1]; xlabel="u", ylabel="v", limits=(-0.5, 1.5, 0, 0.3))
        lines!(ax, u, v; color=:red, linewidth=1.0)

        x = collect(-0.5:0.01:1.5)
        lines!(ax, x, x ./ p.gamma; color=:blue, linestyle=:dash)
        lines!(ax, x, .-x .* (x .- p.theta) .* (x .- 1) .+ p.omega;
            color=:blue, linestyle=:dash)

        fig, Dynamics.save(fig, "fhn-phase")
    end

    _show_result(main())
end

# ╔═╡ ee97872d-b9e9-5714-aee0-537ae4298cdd
md"""
### `ch13_fhn_nullclines.jl`
"""

# ╔═╡ 4bb7c2e9-b9a6-5bb0-9e3c-4761d896a313
let
    _FIGURE_TMP_READY
    # 第 13 章：FHN 零倾斜线 V(1−V)(V−θ) 与 γV
    # 运行（仓库根目录）：julia --project julia/ch13/ch13_fhn_nullclines.jl
    # 输出：images/fhn-nullclines.png


    function main()
        book_theme!()
        V = collect(-2.0:0.01:2.04)
        W, w = fhn_nullclines(V; theta=0.1, gamma_slope=2.0)

        fig = Figure(size=(520, 340))
        ax = Axis(fig[1, 1]; xlabel="V", ylabel="w", limits=(-2, 2.05, nothing, nothing))
        lines!(ax, V, W)
        lines!(ax, V, w)
        fig, Dynamics.save(fig, "fhn-nullclines")
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ 6ff8aa68-f3c3-51fe-8013-279b2c3fa1ff
# ╔═╡ 7fd05be5-65d4-549f-bf7c-b228cb980b4b
# ╔═╡ 80ee560e-dd2b-5c68-ab0f-f959ffdd3ad0
# ╔═╡ 5032cd1a-a927-5029-9309-8edaf882e109
# ╔═╡ e44527b8-7397-5826-b537-0e2dabd8d0cc
# ╔═╡ 8b1c7eac-63c4-54a0-8f9f-d619b6996bda
# ╔═╡ 4b4ab1a5-9c17-5788-ab47-bce07f420f7a
# ╔═╡ 8cdc7f05-c367-5fa8-ad49-8ff6e867f9f3
# ╔═╡ 2a21dc69-2cc4-5988-8459-c1a0415fdc32
# ╔═╡ 70e00376-c0ed-569a-8c12-a442965fd4cb
# ╔═╡ de6ddad6-3cc2-5f93-b64c-fc03b04f467b
# ╔═╡ b1b9f0a4-93b2-5dfa-9a88-9da534bf543e
# ╔═╡ ee97872d-b9e9-5714-aee0-537ae4298cdd
# ╔═╡ 4bb7c2e9-b9a6-5bb0-9e3c-4761d896a313
