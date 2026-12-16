# 第 13 章：FHN 极限环与两条零倾斜线
# 运行（仓库根目录）：julia --project julia/ch13/ch13_fhn_lim.jl
# 输出：images/fhn-phase.png
# RK4 用细步长积分后抽样，避免 ε=0.01 快尺度下的数值失稳。

using CairoMakie
using Dynamics

function main()
    book_theme!()
    p = (theta=0.14, omega=0.112, gamma=2.54, epsilon=0.01)
    traj, = solve_traj(fhn_lim_derivatives, [0.5, 0.09], p, (0.0, 100.0), 50000)
    u = traj[1, 1:50:end]
    v = traj[2, 1:50:end]

    fig = Figure(size=(520, 380))
    ax = Axis(fig[1, 1]; xlabel="u", ylabel="v", limits=(-0.5, 1.5, 0, 0.3))
    lines!(ax, u, v; color=:red, linewidth=1.0)

    x = collect(-0.5:0.01:1.5)
    lines!(ax, x, x ./ p.gamma; color=:blue, linestyle=:dash)
    lines!(ax, x, .-x .* (x .- p.theta) .* (x .- 1) .+ p.omega;
           color=:blue, linestyle=:dash)

    fig, Dynamics.save(fig, "fhn-phase")
end

main()
