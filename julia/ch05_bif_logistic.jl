# 带捕获 Logistic 模型的实根个数分布（鞍结分岔）
# 运行（仓库根目录）：julia --project julia/ch05_bif_logistic.jl
# 输出：images/bif-logistic.svg

using CairoMakie
using Dynamics

function create_bifurcation_plot()
    h_vals = collect(range(0.0, 1.0; length=20))
    a_vals = collect(range(0.0, 1.0; length=20))
    matrix = number_track(h_vals, a_vals)

    fig = Figure(size=(480, 420))
    ax = Axis(fig[1, 1]; xlabel="a", ylabel="h")
    hm = heatmap!(ax, a_vals, h_vals, matrix; colormap=:viridis, colorrange=(0, 3))
    Colorbar(fig[1, 2], hm; label="roots", width=12)

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_bifurcation_plot()
    return fig, Dynamics.save(fig, "bif-logistic")
end

main()
