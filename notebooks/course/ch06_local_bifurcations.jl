### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 6
#> section = 1
#> order = 6
#> title = "第 6 章 局部分岔"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ c5f460bd-d866-55fb-9b51-db9dbe6a6ddd
md"""
# 第 6 章 局部分岔

对应 Typst 源文件：`06-局部分岔.typ`。

代码来源：`julia/ch06/ch06_*.jl`（共 1 个脚本）。
"""

# ╔═╡ fb340169-ac7b-5d74-988c-6f600d234048
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ edc6fa6a-1aa7-5dc5-bda6-5b9ce9e312d0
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

# ╔═╡ 42f6056b-2f8b-5408-9140-c33d5289bbef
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

# ╔═╡ a3694100-ccfd-575d-9334-85225f7cb711
md"""
### `ch06_bif_homoclinic.jl`
"""

# ╔═╡ 7e32bc1d-1a6a-51af-a7c1-6a4f41c5ea59
let
    _FIGURE_TMP_READY
    # 同宿分岔：C 从负到正扫过时轨迹形态的变化
    # 运行（仓库根目录）：julia --project julia/ch06/ch06_bif_homoclinic.jl
    # 输出：images/bif-homoclinic.png


    C_VALUES = (-0.2, -0.1, 0.0, 0.1, 0.19)

    function create_homoclinic_plot()
        fig = Figure(size=(780, 500))
        ax = Axis(fig[1, 1]; xlabel="x", ylabel="y", title="Homoclinic Bifurcation",
            limits=((-1.25, 1.25), (-1.0, 1.0)))

        for C in C_VALUES
            traj, _ = solve_traj(homoclinic, [1.0, 0.0], (C=C,), (0.0, 200.0), 20001)
            lines!(ax, traj[1, :], traj[2, :]; linewidth=0.8, label="C = $C")
        end
        axislegend(ax; position=:rt)

        return fig
    end

    function main()
        book_theme!()
        fig = create_homoclinic_plot()
        return fig, Dynamics.save(fig, "bif-homoclinic")
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ c5f460bd-d866-55fb-9b51-db9dbe6a6ddd
# ╔═╡ fb340169-ac7b-5d74-988c-6f600d234048
# ╔═╡ edc6fa6a-1aa7-5dc5-bda6-5b9ce9e312d0
# ╔═╡ 42f6056b-2f8b-5408-9140-c33d5289bbef
# ╔═╡ a3694100-ccfd-575d-9334-85225f7cb711
# ╔═╡ 7e32bc1d-1a6a-51af-a7c1-6a4f41c5ea59
