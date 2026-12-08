# 庞加莱截面的逐周期半径：打印 9 个采样值（无图，对应 python 侧纯打印脚本）
# 运行（仓库根目录）：julia --project julia/ch04_map_poincare_pts.jl
# 无输出图片；stdout 打印 i = x_i。

using Dynamics

function main()
    N = 900001
    traj, _ = solve_traj(poincare_dx_dt, [1.0, 0.0], NamedTuple(), (0.0, 18π), N)
    for i in 0:8
        println("$i = $(traj[1, 100000 * i + 1])")
    end
    return traj
end

main()
