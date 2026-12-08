# 动力系统右端函数（对应 python/dynamics/systems.py）。
# 约定：f(u, p, t)，out-of-place，p::NamedTuple。
# 已移植：ch01 所需；其余按章补充，与 python 侧保持同名同参数量级。

"""单簧管哨片系统（第 1 章螺旋焦点示例）。`p = (a=1,)`。
分量支持标量或网格数组（对应 numpy 的隐式广播）。"""
function clarinet(u, p, t)
    X, V = u
    return [V, .-X .- (p.a .* V .^ 3 .- V)]
end
clarinet(u, t) = clarinet(u, (a=1,), t)

"""Collins 遗传开关（第 1 章 bistability，第 13 章复用）。无参数。"""
function collins(u, p, t)
    A, B = u
    return [5 ./ (1 .+ B .^ 4) .- A, 5 ./ (1 .+ A .^ 4) .- B]
end
collins(u, t) = collins(u, NamedTuple(), t)
