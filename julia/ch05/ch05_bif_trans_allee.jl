# Allee 效应模型的稳定性分支与流箭头（跨临界分岔）
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bif_trans_allee.jl
# 输出：images/bif-transcritical-allee.png

using CairoMakie
using Dynamics

function create_allee_plot()
    stable_x, stable_y, unstable_x, unstable_y = Float64[], Float64[], Float64[], Float64[]
    zero_x_stable, zero_y_stable = Float64[], Float64[]
    zero_x_unstable, zero_y_unstable = Float64[], Float64[]

    for a in 1:1999
        for (x, sx, sy, ux, uy) in ((a, stable_x, stable_y, unstable_x, unstable_y),
                                    (1000.0, stable_x, stable_y, unstable_x, unstable_y))
            if stability(x, allee, Float64(a))
                push!(sx, a); push!(sy, x)
            else
                push!(ux, a); push!(uy, x)
            end
        end
        if stability(0.0, allee, Float64(a))
            push!(zero_x_stable, a); push!(zero_y_stable, 0.0)
        else
            push!(zero_x_unstable, a); push!(zero_y_unstable, 0.0)
        end
    end

    fig = Figure(size=(540, 420))
    ax = Axis(fig[1, 1]; xlabel="a", ylabel="X")
    lines!(ax, stable_x, stable_y; color=:green, label="stable")
    lines!(ax, unstable_x, unstable_y; color=:red, label="unstable")
    lines!(ax, zero_x_stable, zero_y_stable; color=:green, linestyle=:dashdot,
           label="zero stable")
    lines!(ax, zero_x_unstable, zero_y_unstable; color=:red, linestyle=:dashdot,
           label="zero unstable")

    for (av, xs) in ((300, [-50, 100, 500, 1200]), (500, [-50, 100, 500, 1200]),
                     (1200, [-50, 250, 1110, 1500]))
        arrows_param!(ax, av, xs, allee)
    end

    axislegend(ax; position=:rt)
    return fig, ax
end

function main()
    book_theme!()
    fig, _ = create_allee_plot()
    return fig, Dynamics.save(fig, "bif-transcritical-allee")
end

main()
