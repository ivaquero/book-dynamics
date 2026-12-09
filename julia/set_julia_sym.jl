# Julia 集参数不稳定度
# 用 julia_unstable_measure 复算复平方根表达式

using Dynamics

const A, B = -0.5, 0.3

function main()
    is_unstable = julia_unstable_measure(A, B)
    println(is_unstable)
end

main()
