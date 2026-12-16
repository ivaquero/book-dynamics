### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> order = 0
#> title = "前言"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ 5c995187-dbaa-5cae-b316-b0082b088c9a
md"""
# 前言

对应 Typst 源文件：`00-前言.typ`。该文件没有对应的 `julia/ch*.jl` 绘图脚本，此 notebook 仅作为站点导航占位。
"""

# ╔═╡ 47282b55-3d10-5326-8b93-e7de9a069d32
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 995a6fb5-abaa-508a-b56b-3f95109c878a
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

# ╔═╡ efa72dd2-4b8a-5c9a-8d74-badd9bee913c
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
# ╔═╡ 5c995187-dbaa-5cae-b316-b0082b088c9a
# ╔═╡ 47282b55-3d10-5326-8b93-e7de9a069d32
# ╔═╡ 995a6fb5-abaa-508a-b56b-3f95109c878a
# ╔═╡ efa72dd2-4b8a-5c9a-8d74-badd9bee913c
