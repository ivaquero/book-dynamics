# Leslie 种群矩阵：计算 50 步后的种群向量
# 运行（仓库根目录）：julia --project julia/ch09_leslie.jl
# 输出：终端打印 X(50)

using Dynamics
using LinearAlgebra

function main()
    L = [0.0 3.0 1.0; 0.3 0.0 0.0; 0.0 0.5 0.0]
    X0 = [1000.0, 2000.0, 3000.0]
    X50 = round.(L^50 * X0)
    println("X(50) = $X50")
    return X50
end

main()
