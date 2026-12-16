# 第 12 章：延迟方程 x' = -x(t-τ) 的稳定性切换
# 运行（仓库根目录）：julia --project julia/ch12/ch12_dde_switch.jl
# 输出：images/dde-switch.png

using CairoMakie
using Dynamics

"""分段 Euler（时间步法）：x' = -x(t-τ)，历史 x=1。"""
function solve_steps(tau, t_end, dt)
    n = round(Int, t_end / dt)
    n_tau = round(Int, tau / dt)
    x = ones(n + 1)
    for i in 2:(n + 1)
        x[i] = x[i - 1] - dt * x[max(i - n_tau, 1)]
    end
    return (0:n) .* dt, x
end

function main()
    book_theme!()
    taus = collect(range(0.05, 4.0; length=800))
    root = [lambertw0(-τ) / τ for τ in taus]

    fig = Figure(size=(620, 440))
    ax_r = Axis(fig[1, 1]; xlabel="τ", ylabel="eigenvalue", limits=(nothing, nothing, -1.6, 1.6))
    lines!(ax_r, taus, real.(root); color=:black, linewidth=1.2, label="Re λ")
    lines!(ax_r, taus, imag.(root); color="#7b3294", linestyle=:dash, linewidth=1.0,
           label="Im λ")
    hlines!(ax_r, 0.0; color=:gray, linewidth=0.8)
    vlines!(ax_r, π / 2; color="#d7301f", linestyle=:dot, linewidth=1.2)
    text!(ax_r, π / 2 + 0.12, 0.6; text="τ = π/2", color="#d7301f", fontsize=9)
    axislegend(ax_r; position=:rb)

    ax_x = Axis(fig[2, 1]; xlabel="t", ylabel="x(t)")
    for (tau, color, label) in ((1.0, "#1f77b4", "τ = 1 < π/2"),
                                (2.0, "#ff7f0e", "τ = 2 > π/2"))
        t, x = solve_steps(tau, 30.0, 0.002)
        lines!(ax_x, t, x; color=color, linewidth=1.1, label=label)
    end
    hlines!(ax_x, 0.0; color=:gray, linewidth=0.8)
    axislegend(ax_x; position=:lt)

    fig, Dynamics.save(fig, "dde-switch")
end

main()
