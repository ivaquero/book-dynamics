# SIR 传染病模型：三种初始感染规模下的 S/I/R 时间演化
# 运行（仓库根目录）：julia --project julia/ch02/ch02_mod_sir.jl
# 输出：images/mod-sir.png

using CairoMakie
using Dynamics

const COMPARTMENTS = (("S", "#1f77b4"), ("I", "#ff7f0e"), ("R", "#2ca02c"))

function create_sir_plot()
    tspan = (0.0, 50.0)
    inits = ((9999, 1, 0), (9900, 100, 0), (5000, 5000, 0))
    p = (beta=0.7, gamma=0.2, population=10000.0)

    fig = Figure(size=(960, 330))
    axs = [Axis(fig[1, i]; xlabel="Time (days)",
                title="$(init[1]) susceptible and $(init[2]) infected")
           for (i, init) in enumerate(inits)]
    axs[1].ylabel = "Number of People"

    for (ax, init) in zip(axs, inits)
        traj, ts = solve_traj(SIR, Float64.(collect(init)), p, tspan, 5000)
        for (j, (label, color)) in enumerate(COMPARTMENTS)
            lines!(ax, ts, traj[j, :]; label, color)
        end
        axislegend(ax; position=:rt)
    end

    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_sir_plot()
    return fig, Dynamics.save(fig, "mod-sir")
end

main()
