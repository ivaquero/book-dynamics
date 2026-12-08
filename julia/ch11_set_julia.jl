# Julia 集：z → z² + (0.9+0.5i) 的逃逸时间图
# 运行（仓库根目录）：julia --project julia/ch11_set_julia.jl
# 输出：images/julia-set.svg

using CairoMakie
using Dynamics

function main()
    book_theme!()
    julia = julia_set(complex(0.9, 0.5))
    fig = Figure(size=(560, 520))
    ax = Axis(fig[1, 1]; aspect=1)
    image!(ax, julia'; colormap=:gnuplot2)
    limits!(ax, -1.5, 1.5, -1.5, 1.5)
    hidedecorations!(ax)
    hidespines!(ax)
    return fig, Dynamics.save(fig, "julia-set")
end

main()
