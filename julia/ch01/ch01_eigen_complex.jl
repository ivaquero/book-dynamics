# 分岔课件线性相图（复特征值）：面板 a 不稳定螺点、b 稳定螺点、c 中心。
# 运行（仓库根目录）：julia --project julia/ch01/ch01_eigen_complex.jl
# 输出：images/eigen-complex.png

using CairoMakie
using Dynamics

include(joinpath(@__DIR__, "..", "bif_eigen_common.jl"))

function create_plot()
    return _be_figure(:complex)
end

function main()
    fig = create_plot()
    return fig, Dynamics.save(fig, "eigen-complex")
end

main()
