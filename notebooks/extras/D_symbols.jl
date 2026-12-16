### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> order = 22
#> title = "附录 D 主要符号表"
#> tags = ["extras", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ da2548b3-fd40-5980-b693-c798cf028696
md"""
# 附录 D 主要符号表

对应 Typst 源文件：`D-符号表.typ`。该文件没有对应的 `julia/ch*.jl` 绘图脚本，此 notebook 仅作为站点导航占位。
"""

# ╔═╡ 59d9ba40-cc3f-50d7-abb6-496279f45fde
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ d38338a3-a8f7-5ea7-864f-239ebc948702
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

# ╔═╡ 0cb60b2b-f263-5a10-96bc-d6b505b5db96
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
# ╔═╡ da2548b3-fd40-5980-b693-c798cf028696
# ╔═╡ 59d9ba40-cc3f-50d7-abb6-496279f45fde
# ╔═╡ d38338a3-a8f7-5ea7-864f-239ebc948702
# ╔═╡ 0cb60b2b-f263-5a10-96bc-d6b505b5db96
