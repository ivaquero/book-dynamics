# 动力系统右端函数
# 约定：f(u, p, t)，out-of-place，p::NamedTuple。
# 已移植：ch01–ch04、ch06、ch07 所需；其余按章补充，与 python 侧保持同名同参数量级。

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

"""受迫 Duffing 振子，`p = (alpha=, beta=, omega=, gamma=, k=)`。
默认 `(1, -1, 1.25, 0.5, 0.3)`，右端 `[y, -k*y-beta*x-alpha*x³+gamma*cos(omega*t)]`。"""
function duffing(u, p, t)
    x, y = u
    return [y, .-p.k .* y .- p.beta .* x .- p.alpha .* x .^ 3 .+ p.gamma .* cos.(p.omega .* t)]
end
duffing(u, t) = duffing(u, (alpha=1.0, beta=-1.0, omega=1.25, gamma=0.5, k=0.3), t)

"""四维哈密顿系统，状态顺序 `(p1, p2, q1, q2)`，`p = (w1=, w2=)`。
默认 `(w1=√2, w2=1)`。"""
function hamiltonian_4d(u, p, t)
    p1, p2, q1, q2 = u
    return [.-p.w1 .* q1, .-p.w2 .* q2, p.w1 .* p1, p.w2 .* p2]
end
hamiltonian_4d(u, t) = hamiltonian_4d(u, (w1=sqrt(2.0), w2=1.0), t)

"""庞加莱截面系统 `r' = -y - x·r, y' = x - y·r`，其中 `r = √(x²+y²)`。"""
function poincare_derivatives(u, p, t)
    x, y = u
    r = sqrt(x^2 + y^2)
    return [-y .- x .* r, x .- y .* r]
end
poincare_derivatives(u, t) = poincare_derivatives(u, NamedTuple(), t)

"""同一庞加莱系统的另一命名（python 侧 `poincare_dx_dt`），用于点数扫描脚本。"""
poincare_dx_dt(u, p, t) = poincare_derivatives(u, p, t)
poincare_dx_dt(u, t) = poincare_derivatives(u, t)

"""同宿分岔系统 `p = (C=,)`，右端 `[y+10x(0.1-y²), -x+C]`。"""
function homoclinic(u, p, t)
    x, y = u
    return [y .+ 10 .* x .* (0.1 .- y .^ 2), .-x .+ p.C]
end
homoclinic(u, t) = homoclinic(u, (C=0.0,), t)

"""Liénard 系统 `p = (mu=,)`，右端 `[mu*y-mu*(-x+x³), -x/mu]`；mu 必须非零。"""
function lienard(u, p, t)
    x, y = u
    return [p.mu .* y .- p.mu .* (.-x .+ x .^ 3), .-x ./ p.mu]
end
lienard(u, t) = lienard(u, (mu=1.0,), t)
