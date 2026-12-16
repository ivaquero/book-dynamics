### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 7
#> section = 1
#> order = 7
#> title = "第 7 章 极限环数"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ d3d5df26-eb5e-5fec-b88d-2a85d8d1bb8f
md"""
# 第 7 章 极限环数

对应 Typst 源文件：`07-极限环数.typ`。

代码来源：`julia/ch07/ch07_*.jl`（共 1 个脚本）。
"""

# ╔═╡ 048f3b9b-309a-55a5-bbdc-69151d791986
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 98cb30d2-5c2b-555e-b5e1-dd4732af06ee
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

# ╔═╡ d3c7adb8-7152-5ca5-98fb-e99cfd4b0645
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

# ╔═╡ bfbea446-a895-5d15-a620-caae4d4a2dba
md"""
### `ch07_lienard.jl`
"""

# ╔═╡ 9169d891-814d-564e-b77e-89b0bf790e0b
let
    _FIGURE_TMP_READY
    # Liénard 系统：μ 变化时极限环的诞生
    # 运行（仓库根目录）：julia --project julia/ch07/ch07_lienard.jl
    # 输出：images/lienard.png


    MU_VALUES = (0.5, 1.0, 2.0, 3.0, 4.0, 5.0)

    function create_lienard_plot()
        fig = Figure(size=(780, 520))
        ax = Axis(fig[1, 1]; xlabel="x", ylabel="y", title="Liénard System",
            limits=((-1.5, 1.5), (-5.0, 5.0)))

        for μ in MU_VALUES
            traj, _ = solve_traj(lienard, [1.0, 0.0], (mu=μ,), (0.0, 20.0), 10001)
            lines!(ax, traj[1, :], traj[2, :]; linewidth=0.8, label="μ = $μ")
        end
        axislegend(ax; position=:rt)

        return fig
    end

    function main()
        book_theme!()
        fig = create_lienard_plot()
        return fig, Dynamics.save(fig, "lienard")
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ d3d5df26-eb5e-5fec-b88d-2a85d8d1bb8f
# ╔═╡ 048f3b9b-309a-55a5-bbdc-69151d791986
# ╔═╡ 98cb30d2-5c2b-555e-b5e1-dd4732af06ee
# ╔═╡ d3c7adb8-7152-5ca5-98fb-e99cfd4b0645
# ╔═╡ bfbea446-a895-5d15-a620-caae4d4a2dba
# ╔═╡ 9169d891-814d-564e-b77e-89b0bf790e0b
