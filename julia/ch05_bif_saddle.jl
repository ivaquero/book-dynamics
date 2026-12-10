# 鞍结分岔：抛物线族 y = μ − x² 随 μ 平移
# 原脚本为动画，此处取 5 个代表性 μ 的静态快照
# 运行（仓库根目录）：julia --project julia/ch05_bif_saddle.jl
# 输出：images/bif-saddle.svg

using CairoMakie
using Dynamics

const MUS = (-2.0, -1.0, 0.0, 1.0, 2.0)

function create_saddle_plot()
    x = range(-4.0, 4.0; length=200)
    colors = cgrad(:viridis, length(MUS))

    fig = Figure(size=(540, 420))
    ax = Axis(fig[1, 1]; xlabel="x", ylabel="y", limits=(-4, 4, -3, 3))

    for (mu, color) in zip(MUS, colors)
        lines!(ax, x, mu .- x .^ 2; color, label="μ = $mu")
    end
    hlines!(ax, [0.0]; color=:magenta)
    vlines!(ax, [0.0]; color=:magenta)
    axislegend(ax; position=:lb)

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_saddle_plot()
    return fig, Dynamics.save(fig, "bif-saddle")
end

main()
