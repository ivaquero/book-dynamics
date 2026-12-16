# Hénon 映射的 Lyapunov 指数（QR 法）
# 运行（仓库根目录）：julia --project julia/ch10/ch10_map_henon_lyapunov.jl
# 输出：终端打印 h1, h2
# 注：有限 490 步的混沌轨道对浮点舍入敏感，数值与原书注释可能有 1% 量级差异。

using Dynamics

function main()
    h1, h2 = compute_henon_lyapunov_exponents()
    println("h_1 = $h1")
    println("h_2 = $h2")
    return h1, h2
end

main()
