# Hindmarsh–Rose 系统：3D 极限环 + 向量场箭头，以及 2D 子系统相图
# 运行（仓库根目录）：julia --project julia/ch08/ch08_att_hpg.jl
# 输出：images/attr-hpg.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    # 3D：Euler 1000 步，步长 0.1
    traj, = euler_fixed(HPG, [1.0, 0.2, 2.0], NamedTuple(), 0.1, 1000)
    derivs = [HPG(traj[:, i], 0.0) for i in axes(traj, 2)]
    d = reduce(hcat, derivs)

    # 2D：5 个角度 × 外/内半径，共 10 条轨迹
    coords = Float64[]
    for θ in range(0, 2π; length=5)
        append!(coords, [1.5 * cos(θ), 1.5 * sin(θ), 0.05 * cos(θ), 0.05 * sin(θ)])
    end

    fig = Figure(size=(980, 440))
    ax1 = Axis3(fig[1, 1]; xlabel="P", ylabel="H", zlabel="G",
                title="Limit Cycle of HPG")
    lines!(ax1, traj[1, :], traj[2, :], traj[3, :]; color=:red, label="Limit Cycle of HPG")
    for i in (100, 500, 900)
        arrows3d!(ax1, [traj[1, i]], [traj[2, i]], [traj[3, i]],
                  [d[1, i]], [d[2, i]], [d[3, i]]; color=:red)
    end

    ax2 = Axis(fig[1, 2]; xlabel="H", ylabel="G")
    for k in firstindex(coords):2:(lastindex(coords) - 1)
        t2, = solve_traj(HPG2, [coords[k], coords[k + 1]], NamedTuple(),
                         (0.0, 100.0), 1000)
        lines!(ax2, t2[1, :], t2[2, :]; linewidth=0.5)
    end
    return fig, Dynamics.save(fig, "attr-hpg")
end

main()
