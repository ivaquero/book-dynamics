# Budworm 模型稳定/不稳定平衡点的三维分布
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_saddle_budworm_3d.jl
# 输出：images/bif-budworm-3d.png

using CairoMakie
using Dynamics

function create_3d_bifurcation_plot()
    rs = collect(range(0.0, 0.6; length=20))
    ks = collect(range(0.0, 40.0; length=20))
    stable, unstable = track_in_3D(rs, ks)

    fig = Figure(size=(560, 460))
    ax = Axis3(fig[1, 1]; xlabel="k", ylabel="r", zlabel="X")
    scatter!(ax, stable[1], stable[2], stable[3]; color=:green, markersize=4)
    scatter!(ax, unstable[1], unstable[2], unstable[3]; color=:red, markersize=4)

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_3d_bifurcation_plot()
    return fig, Dynamics.save(fig, "bif-budworm-3d")
end

main()
