# 分岔课件线性相图（相异实特征值）：面板 a 不稳定结点、b 稳定结点、c 鞍点。
# 运行（仓库根目录）：julia --project julia/ch01/ch01_eigen_real_distinct.jl
# 输出：images/eigen-real-distinct.png

using CairoMakie
using Dynamics

include(joinpath(@__DIR__, "..", "bif_eigen_common.jl"))

function create_plot()
    return _be_figure(:real)
end

function main()
    fig = create_plot()
    return fig, Dynamics.save(fig, "eigen-real-distinct")
end

main()
