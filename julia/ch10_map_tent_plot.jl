# 帐篷映射 T(x)=2x (x≤1/2), 2(1−x) (x>1/2) 与恒等线
# 运行（仓库根目录）：julia --project julia/ch10_map_tent_plot.jl
# 输出：images/tent.svg

using CairoMakie
using Dynamics

function main()
    book_theme!()
    μ = 2.0
    X1 = range(0.0, 0.5; length=100)
    X2 = range(0.5, 1.0; length=100)
    X = range(0.0, 1.0; length=200)

    fig = Figure(size=(560, 440))
    ax = Axis(fig[1, 1]; xlabel="x", ylabel="T(x)")
    lines!(ax, X1, μ .* X1; color=:black)
    lines!(ax, X2, μ .* (1 .- X2); color=:black)
    lines!(ax, X, X; color=:red)
    return fig, Dynamics.save(fig, "tent")
end

main()
