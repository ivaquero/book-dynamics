# Leslie 种群矩阵：特征值与特征向量
# 运行（仓库根目录）：julia --project julia/ch09/ch09_leslie_eig.jl
# 输出：终端打印特征值与特征向量（列向量顺序与 numpy 可能不同）

using Dynamics
using LinearAlgebra

function main()
    L = [0.0 3.0 1.0; 0.3 0.0 0.0; 0.0 0.5 0.0]
    dL, VL = eigen(L)
    println("Eigenvalues = $dL")
    println("Eigenvectors = $VL")
    return dL, VL
end

main()
