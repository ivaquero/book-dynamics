# Lorenz 吸引子三维轨迹
# 运行（仓库根目录）：julia --project julia/ch08/ch08_att_lorenz.jl
# 输出：images/attr-lorenz.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    p = (sigma=10.0, beta=2.667, rho=28.0)
    traj, = solve_traj(lorenz, [0.0, 1.0, 1.05], p, (0.0, 100.0), 10000)

    fig = Figure(size=(620, 520))
    ax = Axis3(fig[1, 1]; xlabel="x", ylabel="y", zlabel="z", title="Lorenz Attractor")
    lines!(ax, traj[1, :], traj[2, :], traj[3, :]; color=:blue, linewidth=0.5)
    return fig, Dynamics.save(fig, "attr-lorenz")
end

main()
