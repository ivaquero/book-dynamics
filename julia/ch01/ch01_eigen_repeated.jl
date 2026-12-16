# 重特征值两情形相图（分岔课件风格）
# 面板：a 星形结点（λ=1，可对角化 A=I）、b 退化结点（λ=1，亏损 J=[[1,0],[1,1]]）。
# 运行（仓库根目录）：julia --project julia/ch01/ch01_eigen_repeated.jl
# 输出：images/eigen-repeated.png

using CairoMakie
using Dynamics

include(joinpath(@__DIR__, "..", "bif_eigen_common.jl"))

function create_plot()
    return _be_figure(:repeated)
end

function main()
    fig = create_plot()
    return fig, Dynamics.save(fig, "eigen-repeated")
end

main()
