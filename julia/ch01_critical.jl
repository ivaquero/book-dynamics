# 临界点分类图（第 1 章；对应已删除的 python/ch01_critical.py）。
# 运行（仓库根目录）：julia --project julia/ch01_critical.jl

using CairoMakie
using Dynamics
using LinearAlgebra

function prepare_system_data(coefs=(9 / 7, -4 / 7, 8 / 7, -9 / 7); xy_range=(0, 100, 0, 100), n_points=15)
    A, B = gen_mesh(xy_range, n_points)
    p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
    u, v = derivatives((A, B), p)
    M = [coefs[1] coefs[2]; coefs[3] coefs[4]]
    F = eigen(M)
    vecs = F.vectors[:, sortperm(F.values; rev=true)]  # 与 scipy 列序一致（+1 在前）
    X, Y = (v -> ifelse(isless(v[argmax(abs.(v))], 0), -v, v)).(eachcol(vecs))
    return A, B, u, v, X, Y
end

function solve_trajectory(t_span, xy_init, coefs; n_points=5000)
    p = (a=coefs[1], b=coefs[2], c=coefs[3], d=coefs[4])
    traj, _ = solve_traj(derivatives, xy_init, p, t_span, n_points)
    return traj[1, :], traj[2, :]
end

function plot_eigenvectors!(ax, X, Y; colors=(:blue, :green))
    arrows2d!(ax, [0, 0], [0, 0], [100X[1], 100X[2]], [100Y[1], 100Y[2]];
              normalize=false, color=collect(colors))
    return ax
end

function create_critical_point_plot()
    coefs = (9 / 7, -4 / 7, 8 / 7, -9 / 7)
    A, B, u, v, X, Y = prepare_system_data(coefs)

    fig = Figure(size=(760, 340))
    axs = [Axis(fig[1, i]; aspect=DataAspect()) for i in 1:2]
    for ax in axs
        vector_field!(ax, A, B, u, v)
        xlims!(ax, 0, 100)
        ylims!(ax, 0, 100)
    end

    for (ax, t_span, xy_init, vec, color) in zip(
        axs, [(0, 10), (0, 100)], [[2, 1], [20, 80]], [1, 10], (:blue, :red)
    )
        x, y = solve_trajectory(t_span, xy_init, coefs)
        pillars!(ax, x, y, vec; color)
        plot_eigenvectors!(ax, X, Y)
    end

    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_critical_point_plot()
    return fig, Dynamics.save(fig, "critical-points")
end

main()
