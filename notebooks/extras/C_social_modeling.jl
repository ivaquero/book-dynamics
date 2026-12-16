### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> order = 21
#> title = "附录 C 博弈论与社会科学建模"
#> tags = ["extras", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ 5db00538-89ff-5a59-bfc0-8409e0eb270e
md"""
# 附录 C 博弈论与社会科学建模

对应 Typst 源文件：`C-社会科学建模.typ`。该文件没有对应的 `julia/ch*.jl` 绘图脚本，此 notebook 仅作为站点导航占位。
"""

# ╔═╡ a2cf78d3-7eb6-5631-97ae-53d04a26ccd3
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 972903fc-ee24-5628-bd33-d8baf07ffe42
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

# ╔═╡ 8cbb3ec7-19d7-5f35-b796-945dd14589ed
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

# ╔═╡ Cell order:
# ╔═╡ 5db00538-89ff-5a59-bfc0-8409e0eb270e
# ╔═╡ a2cf78d3-7eb6-5631-97ae-53d04a26ccd3
# ╔═╡ 972903fc-ee24-5628-bd33-d8baf07ffe42
# ╔═╡ 8cbb3ec7-19d7-5f35-b796-945dd14589ed
