### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> order = 20
#> title = "附录 B 自指与复杂性观念"
#> tags = ["extras", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ 4818a202-ed1e-5120-adf7-0b12cf2fa4fb
md"""
# 附录 B 自指与复杂性观念

对应 Typst 源文件：`B-自指与可计算性.typ`。该文件没有对应的 `julia/ch*.jl` 绘图脚本，此 notebook 仅作为站点导航占位。
"""

# ╔═╡ 77b0a9ff-ab1b-57d3-9d3b-28aae1c66c98
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 39080302-6226-5f66-be64-2ac3f5706901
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

# ╔═╡ 298ca28e-8f23-5eea-a08c-7d39acb12ff1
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
# ╔═╡ 4818a202-ed1e-5120-adf7-0b12cf2fa4fb
# ╔═╡ 77b0a9ff-ab1b-57d3-9d3b-28aae1c66c98
# ╔═╡ 39080302-6226-5f66-be64-2ac3f5706901
# ╔═╡ 298ca28e-8f23-5eea-a08c-7d39acb12ff1
