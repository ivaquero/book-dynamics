# 三级食物链：时间序列 + 三维相图
# 运行（仓库根目录）：julia --project julia/ch08/ch08_food_chain.jl
# 输出：images/food-chain.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    p = (a1=5.0, a2=0.1, b1=3.0, b2=2.0, d1=0.4, d2=0.01)
    traj, ts = solve_traj(food_chain, [1.0, 0.5, 8.0], p, (0.0, 400.0), 1000)

    fig = Figure(size=(960, 420))
    ax1 = Axis(fig[1, 1]; xlabel="Time", ylabel="Population")
    lines!(ax1, ts, traj[1, :]; label="Plant")
    lines!(ax1, ts, traj[2, :]; label="Herbivoor")
    lines!(ax1, ts, traj[3, :]; label="Carnivoor")
    axislegend(ax1; position=:rt)

    ax2 = Axis3(fig[1, 2]; xlabel="X", ylabel="Y", zlabel="Z")
    lines!(ax2, traj[1, :], traj[2, :], traj[3, :])
    return fig, Dynamics.save(fig, "food-chain")
end

main()
