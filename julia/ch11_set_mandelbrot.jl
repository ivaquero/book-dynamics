# Mandelbrot 集：1000×1000 网格、50 次迭代的逃逸计数
# 运行（仓库根目录）：julia --project julia/ch11_set_mandelbrot.jl
# 输出：images/mandelbrot-set.svg

using CairoMakie
using Dynamics

function main()
    book_theme!()
    X, Y, Q = complex_set(50, 1000, (-2.0, 2.0, -2.0, 2.0); fractal="Mandelbrot")
    fig = Figure(size=(620, 580))
    ax = Axis(fig[1, 1]; aspect=1, xlabel="Re(c)", ylabel="Im(c)")
    heatmap!(ax, X, Y, Q; colormap=:greys)
    return fig, Dynamics.save(fig, "mandelbrot-set")
end

main()
