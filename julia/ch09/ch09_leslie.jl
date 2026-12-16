# Leslie 种群矩阵：计算 50 步后的种群向量，并绘制第 9 章算例的收敛图
# 运行（仓库根目录）：julia --project julia/ch09/ch09_leslie.jl
# 输出：终端打印 X(50)；图片 images/leslie.png

using CairoMakie
using Dynamics
using LinearAlgebra

function main()
    L = [0.0 3.0 1.0; 0.3 0.0 0.0; 0.0 0.5 0.0]
    X0 = [1000.0, 2000.0, 3000.0]
    X50 = round.(L^50 * X0)
    println("X(50) = $X50")

    # 图：左为三个年龄组的数量（对数轴，进入 λ₁^t 增长后呈直线）；
    #     右为年龄比例收敛到主特征向量方向
    book_theme!()
    traj = [X0]
    for _ in 1:60
        push!(traj, L * traj[end])
    end
    ts = 0:60
    labels = ["x_1", "x_2", "x_3"]
    shares = [[x[i] / sum(x) for x in traj] for i in 1:3]

    fig = Figure(size = (700, 300))
    ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "x_i(t)", yscale = log)
    for i in 1:3
        lines!(ax1, ts, [x[i] for x in traj]; label = labels[i])
    end
    axislegend(ax1; position = :rb)

    ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "share", limits = (0, 60, 0, 1))
    for i in 1:3
        lines!(ax2, ts, shares[i]; label = labels[i])
    end
    axislegend(ax2; position = :rt)

    fig, Dynamics.save(fig, "leslie")
    return X50
end

main()
