# 动力系统右端函数
# 约定：f(u, p, t)，out-of-place，p::NamedTuple。
# 已移植：ch01、ch02、ch03 所需；其余按章补充，与 python 侧保持同名同参数量级。

"""单簧管哨片系统`p = (a=1,)`。
分量支持标量或网格数组（对应 numpy 的隐式广播）。"""
function clarinet(u, p, t)
    X, V = u
    return [V, .-X .- (p.a .* V .^ 3 .- V)]
end
clarinet(u, t) = clarinet(u, (a=1,), t)

"""Collins 遗传开关。无参数。"""
function collins(u, p, t)
    A, B = u
    return [5 ./ (1 .+ B .^ 4) .- A, 5 ./ (1 .+ A .^ 4) .- B]
end
collins(u, t) = collins(u, NamedTuple(), t)

"""Lotka-Volterra 捕食-被捕食系统，`p = (a=, b=, c=, d=)`。
默认系数 `(a=0.5, b=0.01, c=0.2, d=0.005)` 与 python 侧一致。
`u` 可为标量点，也可为网格矩阵元组（逐元素广播）。"""
function lotka_volterra(u, p, t)
    x, y = u
    return [p.a .* x .- p.b .* x .* y, .-p.c .* y .+ p.d .* x .* y]
end
lotka_volterra(u, t) = lotka_volterra(u, (a=0.5, b=0.01, c=0.2, d=0.005), t)

"""Holling-Tanner 捕食-被捕食系统，`p = (K=, α=, c=)`。
默认 `(K=7, α=6/7, c=0.2)`，对应 python 侧同名函数的默认参数。"""
function Holling_Tanner(u, p, t)
    x, y = u
    return [x .* (1 .- x ./ p.K) .- p.α .* x .* y ./ (1 .+ x),
            p.c .* y .* (1 .- 0.5 .* y ./ x)]
end
Holling_Tanner(u, t) = Holling_Tanner(u, (K=7.0, α=6 / 7, c=0.2), t)

"""单变量 Logistic 增长方程，`p = (r=, K=)`，默认 `(r=0.05, K=100)`。
python 侧返回标量供 solve_ivp 使用；此处返回长度 1 向量以适配 solve_traj。"""
logistic_eq(u, p, t) = [p.r .* u[1] .* (1 .- u[1] ./ p.K)]
logistic_eq(u, t) = logistic_eq(u, (r=0.05, K=100.0), t)

"""SIR 传染病模型，状态顺序 `(S, I, R)`，`p = (beta=, gamma=, population=)`。
默认 `(beta=0.7, gamma=0.2, population=10000)`。"""
function SIR(u, p, t)
    S, II, _ = u
    infection = p.beta .* S .* II ./ p.population
    return [.-infection, infection .- p.gamma .* II, p.gamma .* II]
end
SIR(u, t) = SIR(u, (beta=0.7, gamma=0.2, population=10000.0), t)

"""SEIR 传染病模型，状态顺序 `(S, E, I, R)`。
`p = (rho=, population=, alpha=, beta=, gamma=)`；rho 必给，其余取 python 默认值。"""
function SEIR(u, p, t)
    S, E, II, _ = u
    infection = p.rho .* p.beta .* S .* II ./ p.population
    return [.-infection, infection .- p.alpha .* E,
            p.alpha .* E .- p.gamma .* II, p.gamma .* II]
end
SEIR(u, rho::Real, t) = SEIR(u, (rho=rho, population=1e6, alpha=0.2, beta=0.266, gamma=1 / 14), t)

"""简化 Duffing 振子，`p = (eps=,)`，默认 `eps=0.01`，状态顺序 `(x, y)`。
右端为 `[y, eps*x^3 - x]`；eps→0 时退化为简谐振子 x=cos(t)。"""
function duffing_simple(u, p, t)
    x, y = u
    return [y, p.eps .* x .^ 3 .- x]
end
duffing_simple(u, t) = duffing_simple(u, (eps=0.01,), t)

"""哈密顿量 `H(x, y) = y²/2 - 5 cos(x)`（非右端函数，无 t 参数）。
x、y 可为标量或网格矩阵（逐元素广播）。"""
hamiltonian_fun(x, y) = y .^ 2 ./ 2 .- 5 .* cos.(x)
