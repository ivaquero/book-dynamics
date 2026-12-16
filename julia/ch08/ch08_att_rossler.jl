# Rössler 吸引子：固定步长 Euler 积分（对应 python euler_fixed）
# 运行（仓库根目录）：julia --project julia/ch08/ch08_att_rossler.jl
# 输出：images/attr-rossler.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    traj, = euler_fixed(rossler, [1.0, 1.0, 1.0], (a=0.2, b=0.2, c=6.3),
                        0.01, 50000)
    # SVG 抽样以控制文件体积（每隔 5 点取一点）
    colax = axes(traj, 2)
    idx = first(colax):5:last(colax)
    fig = Figure(size=(620, 520))
    ax = Axis3(fig[1, 1]; xlabel="x", ylabel="y", zlabel="z", title="Rossler Attractor")
    lines!(ax, traj[1, idx], traj[2, idx], traj[3, idx]; linewidth=0.5)
    return fig, Dynamics.save(fig, "attr-rossler")
end

main()
