# Budworm 模型的根个数分布（红/橙双色）
# 运行（仓库根目录）：julia --project julia/ch05_bif_saddle_budworm.jl
# 输出：images/bif-budworm.svg

using CairoMakie
using Dynamics

function create_budworm_plot()
    rs = collect(range(0.0, 0.6; length=20))
    ks = collect(range(0.0, 40.0; length=20))
    matrix = number_track(rs, ks)

    fig = Figure(size=(520, 440))
    ax = Axis(fig[1, 1]; xlabel="k", ylabel="r")
    hm = heatmap!(ax, ks, rs, matrix; colormap=cgrad([:red, :orange]),
                  colorrange=(1, 3), interpolate=false)
    Colorbar(fig[1, 2], hm; ticks=[1, 2, 3], width=12)

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_budworm_plot()
    return fig, Dynamics.save(fig, "bif-budworm")
end

main()
