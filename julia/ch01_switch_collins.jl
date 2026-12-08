# Collins 遗传开关相图（第 1 章，第 13 章复用；对应已删除的 python/ch01_switch_collins.py）。
# 运行（仓库根目录）：julia --project julia/ch01_switch_collins.jl

using CairoMakie
using Dynamics

function prepare_vector_field_data(xy_range=(0, 5, 0, 5), n_points=10)
    A, B = gen_mesh(xy_range, n_points)
    u, v = collins((A, B), NamedTuple(), 0.0)
    return A, B, u, v
end

function plot_nullclines!(ax; x_range=(0, 5, 0.1))
    t = range(x_range[1], x_range[2]; step=x_range[3])
    nc = 5 ./ (1 .+ t .^ 4)
    lines!(ax, t, nc)
    lines!(ax, nc, t)
    return ax
end

function create_switch_collins_plot()
    A, B, u, v = prepare_vector_field_data()

    fig = Figure(size=(480, 420))
    ax = Axis(fig[1, 1])

    vector_field!(ax, A, B, u, v; lengthscale=0.25)
    plot_nullclines!(ax)

    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_switch_collins_plot()
    return fig, Dynamics.save(fig, "switch-collins")
end

main()
