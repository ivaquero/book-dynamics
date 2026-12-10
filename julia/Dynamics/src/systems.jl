# 动力系统右端函数
# 约定：f(u, p, t)，out-of-place，p::NamedTuple。

# 全书默认参数集中定义：各系统与 python 侧一致的默认值单点维护。
# 每个字段与对应函数 docstring 的 `p = (...)` 一一对应；便捷重载 f(u,t)
# 统一从此取值，避免默认值散落在 20+ 处重载中各自漂移。
const DEFAULT_PARAMS = (
    clarinet            = (a=1,),
    lotka_volterra      = (a=0.5, b=0.01, c=0.2, d=0.005),
    Holling_Tanner      = (K=7.0, α=6 / 7, c=0.2),
    logistic_eq         = (r=0.05, K=100.0),
    SIR                 = (beta=0.7, gamma=0.2, population=10000.0),
    SEIR                = (population=1e6, alpha=0.2, beta=0.266, gamma=1 / 14),
    duffing_simple      = (eps=0.01,),
    duffing             = (alpha=1.0, beta=-1.0, omega=1.25, gamma=0.5, k=0.3),
    hamiltonian_4d      = (w1=sqrt(2.0), w2=1.0),
    homoclinic          = (C=0.0,),
    lienard             = (mu=1.0,),
    lorenz              = (sigma=10.0, beta=2.667, rho=28.0),
    rossler             = (a=0.2, b=0.2, c=6.3),
    food_chain          = (a1=5.0, a2=0.1, b1=3.0, b2=2.0, d1=0.4, d2=0.01),
    bz_reaction         = (q=3.1746e-5, f=1.0, eps=0.0099, delta=2.4802e-5),
    henon               = (a=1.2, b=0.4),
    mckey_glass         = (L=6.0, Vmax=16.0),
    FHN                 = (I_ext=0.0, a=0.1, gamma=1.0, epsilon=0.01),
    FHN_coupled         = (R=45.0, a=0.1, gamma=0.5, epsilon=0.008),
    fhn_lim_derivatives = (theta=0.14, omega=0.112, gamma=2.54, epsilon=0.01),
    fhn_nullclines      = (theta=0.1, gamma_slope=2.0),
    hopf                = (mu=1.0,),
    snic                = (mu=1.0,),
)

"""单簧管哨片系统`p = (a=1,)`。
分量支持标量或网格数组（对应 numpy 的隐式广播）。"""
function clarinet(u, p, t)
    X, V = u
    return [V, -X .- (p.a .* V .^ 3 .- V)]
end
clarinet(u, t) = clarinet(u, DEFAULT_PARAMS.clarinet, t)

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
    return [p.a .* x .- p.b .* x .* y, -p.c .* y .+ p.d .* x .* y]
end
lotka_volterra(u, t) = lotka_volterra(u, DEFAULT_PARAMS.lotka_volterra, t)

"""Holling-Tanner 捕食-被捕食系统，`p = (K=, α=, c=)`。
默认 `(K=7, α=6/7, c=0.2)`，对应 python 侧同名函数的默认参数。"""
function Holling_Tanner(u, p, t)
    x, y = u
    return [x .* (1 .- x ./ p.K) .- p.α .* x .* y ./ (1 .+ x),
            p.c .* y .* (1 .- 0.5 .* y ./ x)]
end
Holling_Tanner(u, t) = Holling_Tanner(u, DEFAULT_PARAMS.Holling_Tanner, t)

"""单变量 Logistic 增长方程，`p = (r=, K=)`，默认 `(r=0.05, K=100)`。
python 侧返回标量供 solve_ivp 使用；此处返回长度 1 向量以适配 solve_traj。"""
logistic_eq(u, p, t) = [p.r .* u[1] .* (1 .- u[1] ./ p.K)]
logistic_eq(u, t) = logistic_eq(u, DEFAULT_PARAMS.logistic_eq, t)

"""SIR 传染病模型，状态顺序 `(S, I, R)`，`p = (beta=, gamma=, population=)`。
默认 `(beta=0.7, gamma=0.2, population=10000)`。"""
function SIR(u, p, t)
    S, II, _ = u
    infection = p.beta .* S .* II ./ p.population
    return [-infection, infection .- p.gamma .* II, p.gamma .* II]
end
SIR(u, t) = SIR(u, DEFAULT_PARAMS.SIR, t)

"""SEIR 传染病模型，状态顺序 `(S, E, I, R)`。
`p = (rho=, population=, alpha=, beta=, gamma=)`；rho 必给，其余取 python 默认值。"""
function SEIR(u, p, t)
    S, E, II, _ = u
    infection = p.rho .* p.beta .* S .* II ./ p.population
    return [-infection, infection .- p.alpha .* E,
            p.alpha .* E .- p.gamma .* II, p.gamma .* II]
end
SEIR(u, rho::Real, t) = SEIR(u, (rho=rho, DEFAULT_PARAMS.SEIR...), t)

"""简化 Duffing 振子，`p = (eps=,)`，默认 `eps=0.01`，状态顺序 `(x, y)`。
右端为 `[y, eps*x^3 - x]`；eps→0 时退化为简谐振子 x=cos(t)。"""
function duffing_simple(u, p, t)
    x, y = u
    return [y, p.eps .* x .^ 3 .- x]
end
duffing_simple(u, t) = duffing_simple(u, DEFAULT_PARAMS.duffing_simple, t)

"""哈密顿量 `H(x, y) = y²/2 - 5 cos(x)`（非右端函数，无 t 参数）。
x、y 可为标量或网格矩阵（逐元素广播）。"""
hamiltonian_fun(x, y) = y .^ 2 ./ 2 .- 5 .* cos.(x)

"""受迫 Duffing 振子，`p = (alpha=, beta=, omega=, gamma=, k=)`。
默认 `(1, -1, 1.25, 0.5, 0.3)`，右端 `[y, -k*y-beta*x-alpha*x³+gamma*cos(omega*t)]`。"""
function duffing(u, p, t)
    x, y = u
    return [y, -p.k .* y .- p.beta .* x .- p.alpha .* x .^ 3 .+ p.gamma .* cos.(p.omega .* t)]
end
duffing(u, t) = duffing(u, DEFAULT_PARAMS.duffing, t)

"""四维哈密顿系统，状态顺序 `(p1, p2, q1, q2)`，`p = (w1=, w2=)`。
默认 `(w1=√2, w2=1)`。"""
function hamiltonian_4d(u, p, t)
    p1, p2, q1, q2 = u
    return [-p.w1 .* q1, -p.w2 .* q2, p.w1 .* p1, p.w2 .* p2]
end
hamiltonian_4d(u, t) = hamiltonian_4d(u, DEFAULT_PARAMS.hamiltonian_4d, t)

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
    return [y .+ 10 .* x .* (0.1 .- y .^ 2), -x .+ p.C]
end
homoclinic(u, t) = homoclinic(u, DEFAULT_PARAMS.homoclinic, t)

"""Liénard 系统 `p = (mu=,)`，右端 `[mu*y-mu*(-x+x³), -x/mu]`；mu 必须非零。"""
function lienard(u, p, t)
    x, y = u
    return [p.mu .* y .- p.mu .* (-x .+ x .^ 3), -x ./ p.mu]
end
lienard(u, t) = lienard(u, DEFAULT_PARAMS.lienard, t)

"""Lorenz 系统，状态 `(x, y, z)`，`p = (sigma=, beta=, rho=)`。
默认 `(10, 2.667, 28)`，与 python 侧 ch08 脚本一致。"""
function lorenz(u, p, t)
    x, y, z = u
    return [-p.sigma .* (x .- y), p.rho .* x .- y .- x .* z, -p.beta .* z .+ x .* y]
end
lorenz(u, t) = lorenz(u, DEFAULT_PARAMS.lorenz, t)

"""Rössler 系统，状态 `(x, y, z)`，`p = (a=, b=, c=)`，默认 `(0.2, 0.2, 6.3)`。"""
function rossler(u, p, t)
    x, y, z = u
    return [-y .- z, x .+ p.a .* y, p.b .+ x .* z .- p.c .* z]
end
rossler(u, t) = rossler(u, DEFAULT_PARAMS.rossler, t)

"""三维 Hindmarsh–Rose (HPG) 系统，状态 `(P, H, G)`，无参数。"""
function HPG(u, p, t)
    P, H, G = u
    h = 1 ./ (1 .+ G .^ 9) .- 0.2 .* H
    pp = H .- 0.2 .* P
    g = P .- 0.2 .* G
    return [pp, h, g]
end
HPG(u, t) = HPG(u, NamedTuple(), t)

"""二维 HPG 子系统，状态 `(H, G)`，无参数。"""
function HPG2(u, p, t)
    H, G = u
    return [1 ./ (1 .+ G .^ 9) .- 0.2 .* H, H .- 0.2 .* G]
end
HPG2(u, t) = HPG2(u, NamedTuple(), t)

"""三级食物链系统，状态 `(X, Y, Z)`，`p = (a1=, a2=, b1=, b2=, d1=, d2=)`。"""
function food_chain(u, p, t)
    X, Y, Z = u
    dX = X .* (1 .- X) .- p.a1 .* X ./ (1 .+ p.b1 .* X) .* Y
    dY = (p.a1 .* X ./ (1 .+ p.b1 .* X) .* Y .- p.d1 .* Y
          .- p.a2 .* Y ./ (1 .+ p.b2 .* Y) .* Z)
    dZ = p.a2 .* Y ./ (1 .+ p.b2 .* Y) .* Z .- p.d2 .* Z
    return [dX, dY, dZ]
end
food_chain(u, t) = food_chain(u, DEFAULT_PARAMS.food_chain, t)

"""Belousov–Zhabotinsky 反应，状态 `(x, y, z)`，`p = (q=, f=, eps=, delta=)`。"""
function bz_reaction(u, p, t)
    x, y, z = u
    return [(p.q .* y .- x .* y .+ x .* (1 .- x)) ./ p.eps,
            (-p.q .* y .- x .* y .+ p.f .* z) ./ p.delta,
            x .- z]
end
bz_reaction(u, t) = bz_reaction(u, DEFAULT_PARAMS.bz_reaction, t)

"""Logistic 映射 `T(x) = r·x·(1−x)`（离散映射，非 ODE 右端）。"""
logistic_map(x, r) = r .* x .* (1 .- x)

"""Hénon 映射 `p = (a=1.2, b=0.4)`，返回下一状态 `(xn, yn)` 元组（离散映射，非 ODE 右端）。"""
henon(u, p::NamedTuple) = (1 .- p.a .* (u[1] * u[1]) .+ u[2], p.b .* u[1])
henon(u, a::Real, b::Real) = henon(u, (a=a, b=b))
henon(u) = henon(u, DEFAULT_PARAMS.henon)

"""Mackey–Glass 延迟方程右端 `dX/dt = L - Vmax·Xτⁿ/(1+Xτⁿ)·X`，
`p = (n=, L=, Vmax=)`；注意参数顺序是 `(X, Xτ, p, t)`。"""
function mckey_glass(X, Xτ, p, t=0.0)
    z = Xτ .^ p.n
    return p.L .- p.Vmax .* z ./ (1 .+ z) .* X
end
mckey_glass(X, Xτ, n::Real) = mckey_glass(X, Xτ, (n=n, DEFAULT_PARAMS.mckey_glass...))

"""FitzHugh–Nagumo 神经元，`p = (I_ext=, a=, gamma=, epsilon=)`，状态 `(V, w)`。"""
function FHN(u, p::NamedTuple, t::Real=0.0)
    V, w = u
    du = (-w .+ V .* (1 .- V) .* (V .- p.a) .+ p.I_ext) ./ p.epsilon
    return [du, V .- p.gamma .* w]
end
FHN(u, t::Real) = FHN(u, DEFAULT_PARAMS.FHN, t)

"""按 `[start, stop]` 施加外部电流的单神经元 FHN；返回 `f(u, p, t)` 供积分器使用。"""
function pulsed_FHN(start, stop, I; a=0.1, gamma=1.0, epsilon=0.01)
    return function (u, p, t)
        Iext = start <= t <= stop ? I : 0.0
        return FHN(u, (I_ext=Iext, a=a, gamma=gamma, epsilon=epsilon), t)
    end
end

"""电阻耦合的双 FHN 神经元，`p = (I_ext=, R=, a=, gamma=, epsilon=)`，
状态 `(V1, w1, V2, w2)`；第二神经元不受外电流驱动。"""
function FHN_coupled(u, I_ext; R=DEFAULT_PARAMS.FHN_coupled.R, a=DEFAULT_PARAMS.FHN_coupled.a,
                     gamma=DEFAULT_PARAMS.FHN_coupled.gamma, epsilon=DEFAULT_PARAMS.FHN_coupled.epsilon)
    V1, w1, V2, w2 = u
    i21 = (V2 - V1) / R
    i12 = (V1 - V2) / R
    return [(-w1 + V1 * (1 - V1) * (V1 - a) + i21 + I_ext) / epsilon,
            V1 - gamma * w1,
            (-w2 + V2 * (1 - V2) * (V2 - a) + i12) / epsilon,
            V2 - gamma * w2]
end
FHN_coupled(u, p::NamedTuple, t=0.0) =
    FHN_coupled(u, p.I_ext; R=get(p, :R, DEFAULT_PARAMS.FHN_coupled.R),
                a=get(p, :a, DEFAULT_PARAMS.FHN_coupled.a),
                gamma=get(p, :gamma, DEFAULT_PARAMS.FHN_coupled.gamma),
                epsilon=get(p, :epsilon, DEFAULT_PARAMS.FHN_coupled.epsilon))

"""按 `[start, stop]` 施加外部电流的双神经元 FHN；返回 `f(u, p, t)` 供积分器使用。"""
function pulsed_FHN_coupled(start, stop, I; R=DEFAULT_PARAMS.FHN_coupled.R, a=DEFAULT_PARAMS.FHN_coupled.a,
                            gamma=DEFAULT_PARAMS.FHN_coupled.gamma, epsilon=DEFAULT_PARAMS.FHN_coupled.epsilon)
    par = (I_ext=0.0, R, a, gamma, epsilon)
    return function (u, p, t)
        Iext = start <= t <= stop ? I : 0.0
        return FHN_coupled(u, merge(par, (I_ext=Iext,)), t)
    end
end

"""FHN 极限环模型，`p = (theta=, omega=, gamma=, epsilon=)`。"""
function fhn_lim_derivatives(u, p::NamedTuple, t::Real=0.0)
    x, y = u
    return [-x .* (x .- p.theta) .* (x .- 1) .- y .+ p.omega,
            p.epsilon .* (x .- p.gamma .* y)]
end
fhn_lim_derivatives(u, t::Real) = fhn_lim_derivatives(u, DEFAULT_PARAMS.fhn_lim_derivatives, t)
