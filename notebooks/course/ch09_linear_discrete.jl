### A Pluto.jl notebook ###
# 1.0.3

#> [frontmatter]
#> chapter = 9
#> section = 1
#> order = 9
#> title = "第 9 章 线性离散"
#> tags = ["course", "track_comp", "Pluto", "Dynamics"]
#> layout = "layout.jlhtml"

using Markdown
using InteractiveUtils

# ╔═╡ 607c21b8-94e2-5710-8b00-76dba8a61e32
md"""
# 第 9 章 线性离散

对应 Typst 源文件：`09-线性离散.typ`。

代码来源：`julia/ch09/ch09_*.jl`（共 2 个脚本）。
"""

# ╔═╡ ce72b5ea-6ad8-54d2-bb93-a086b538989e
begin
    using Pkg
    if isfile("../../Project.toml")
        Pkg.activate("../..")
        Pkg.instantiate()
    else
        println(pwd())
    end
end

# ╔═╡ 5fc2d8d6-5e24-53b3-923f-64e3a7ee0cda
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

# ╔═╡ 0b94cbad-719a-5715-ac1b-a4907bf2f2bf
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

# ╔═╡ 1bb79def-8861-5a25-8bfa-aed784eac40a
md"""
### `ch09_leslie.jl`
"""

# ╔═╡ 89ecc43f-f4c4-5c68-9214-2c474a04abda
let
    _FIGURE_TMP_READY
    # Leslie 种群矩阵：计算 50 步后的种群向量，并绘制第 9 章算例的收敛图
    # 运行（仓库根目录）：julia --project julia/ch09/ch09_leslie.jl
    # 输出：终端打印 X(50)；图片 images/leslie.png


    function main()
        L = [0.0 3.0 1.0; 0.3 0.0 0.0; 0.0 0.5 0.0]
        X0 = [1000.0, 2000.0, 3000.0]
        X50 = round.(L^50 * X0)
        println("X(50) = $X50")

        # 图：左为三个年龄组的数量（对数轴，进入 λ₁^t 增长后呈直线）；
        #     右为年龄比例收敛到主特征向量方向
        book_theme!()
        traj = [X0]
        for _ in 1:60
            push!(traj, L * traj[end])
        end
        ts = 0:60
        labels = ["x_1", "x_2", "x_3"]
        shares = [[x[i] / sum(x) for x in traj] for i in 1:3]

        fig = Figure(size=(700, 300))
        ax1 = Axis(fig[1, 1]; xlabel="t", ylabel="x_i(t)", yscale=log)
        for i in 1:3
            lines!(ax1, ts, [x[i] for x in traj]; label=labels[i])
        end
        axislegend(ax1; position=:rb)

        ax2 = Axis(fig[1, 2]; xlabel="t", ylabel="share", limits=(0, 60, 0, 1))
        for i in 1:3
            lines!(ax2, ts, shares[i]; label=labels[i])
        end
        axislegend(ax2; position=:rt)

        fig, Dynamics.save(fig, "leslie")
        return X50
    end

    _show_result(main())
end

# ╔═╡ 9771acd9-0890-5d2b-a992-20b040f094dc
md"""
### `ch09_leslie_eig.jl`
"""

# ╔═╡ c96ec69c-32f9-5706-a1db-6616a2cb5146
let
    _FIGURE_TMP_READY
    # Leslie 种群矩阵：特征值与特征向量
    # 运行（仓库根目录）：julia --project julia/ch09/ch09_leslie_eig.jl
    # 输出：终端打印特征值与特征向量（列向量顺序与 numpy 可能不同）


    function main()
        L = [0.0 3.0 1.0; 0.3 0.0 0.0; 0.0 0.5 0.0]
        dL, VL = eigen(L)
        println("Eigenvalues = $dL")
        println("Eigenvectors = $VL")
        return dL, VL
    end

    _show_result(main())
end

# ╔═╡ Cell order:
# ╔═╡ 607c21b8-94e2-5710-8b00-76dba8a61e32
# ╔═╡ ce72b5ea-6ad8-54d2-bb93-a086b538989e
# ╔═╡ 5fc2d8d6-5e24-53b3-923f-64e3a7ee0cda
# ╔═╡ 0b94cbad-719a-5715-ac1b-a4907bf2f2bf
# ╔═╡ 1bb79def-8861-5a25-8bfa-aed784eac40a
# ╔═╡ 89ecc43f-f4c4-5c68-9214-2c474a04abda
# ╔═╡ 9771acd9-0890-5d2b-a992-20b040f094dc
# ╔═╡ c96ec69c-32f9-5706-a1db-6616a2cb5146
