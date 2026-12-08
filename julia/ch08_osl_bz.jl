# Belousov–Zhabotinsky 振荡反应：三种物质浓度时间序列
# 运行（仓库根目录）：julia --project julia/ch08_osl_bz.jl
# 输出：images/reaction-bz.svg

using CairoMakie
using Dynamics

function main()
    book_theme!()
    p = (q=3.1746e-5, f=1.0, eps=0.0099, delta=2.4802e-5)
    traj, ts = solve_traj(bz_reaction, [0.0, 0.0, 0.1], p, (0.0, 50.0), 10000)

    fig = Figure(size=(1050, 300))
    labels = ("HBrO₂", "Br⁻", "Ce⁴⁺")
    colors = (:blue, :red, :magenta)
    for i in 1:3
        ax = Axis(fig[1, i]; xlabel="t", ylabel="relative concentration of $(labels[i])")
        lines!(ax, ts, traj[i, :]; color=colors[i])
    end
    return fig, Dynamics.save(fig, "reaction-bz")
end

main()
