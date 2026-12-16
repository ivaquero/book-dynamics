# 对称矩阵正交对角化示意（第 1/15 章；对应已删除的 python/ch01_orthogonalization.py）。
# 运行（仓库根目录）：julia --project julia/ch01/ch01_orthogonalization.jl

using CairoMakie
using Dynamics
using LinearAlgebra

function prepare_system_matrix(a=2, b=1, c=1, d=2)
    m = [a b; c d]
    return m, eigen(m).values
end

function plot_panel!(ax, p, ic; n=1000)
    for x0 in ic, y0 in ic
        traj, _ = solve_traj(derivatives, [x0, y0], p, (0, 4), n)
        lines!(ax, traj[1, :], traj[2, :]; color=:red)
        traj, _ = solve_traj(derivatives, [x0, y0], p, (-4, 0), n)
        lines!(ax, traj[1, :], traj[2, :]; color=:red)
    end
    A, B = gen_mesh((-1, 1, -1, 1), 10)
    u, v = derivatives((A, B), p)
    vector_field!(ax, A, B, u, v; color=:blue, lengthscale=0.1)
    return ax
end

function create_orthogonalization_plot()
    _, eigs = prepare_system_matrix()
    λs = sort(real.(eigs))

    fig = Figure(size=(720, 320))
    axs = [Axis(fig[1, i]; aspect=DataAspect()) for i in 1:2]
    ic = range(-1, 1; length=5)

    for (i, ax) in enumerate(axs)
        p = i == 1 ? (a=2, b=1, c=1, d=2) : (a=λs[1], b=0, c=0, d=λs[2])
        plot_panel!(ax, p, ic)
        xlims!(ax, -1, 1)
        ylims!(ax, -1, 1)
    end
    axs[1].xlabel, axs[1].ylabel = "x", "y"
    axs[2].xlabel, axs[2].ylabel = "u", "v"
    for ax in axs
        ax.xticks = -1:0.5:1
    end

    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_orthogonalization_plot()
    return fig, Dynamics.save(fig, "orthogonalization")
end

main()
