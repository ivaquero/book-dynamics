# 教学性数值积分器
# 与书正文算法逐行对应，刻意不代理给 DifferentialEquations。

"""
    euler_fixed(f, u0, p, h, n_steps; t0=0.0, T=Float64) -> (traj, times)

定步长显式 Euler。`f::Function` 形如 `f(u, p, t)`。
`traj` 为 `dim × n_steps` 矩阵，第 i 列为第 i 步开始时的状态（与
python 侧 traj 的第 i 行转置对应）；`times` 逐步累加，与 python 侧
`t += step_size` 的浮点行为一致。`T` 控制状态与时间向量的数值类型。
"""
function euler_fixed(f, u0, p, h, n_steps; t0=0.0, T=Float64)
    u = [T(x) for x in vec(u0)]
    dim = length(u)
    hT = T(h)
    traj = Matrix{T}(undef, dim, n_steps)
    times = Vector{T}(undef, n_steps)
    t = T(t0)
    for i in 1:n_steps
        traj[:, i] = u
        times[i] = t
        du = f(u, p, t)
        u = u + hT .* du
        t = t + hT
    end
    return traj, times
end

"""
    euler_delay(f, x0, p, h, n_steps, tau; history_value=0.5, T=Float64) -> x

定步长显式 Euler 求解标量延迟方程。`f(x, x_tau, p, t)` 为右端；`t <= tau` 时
取常数历史值，与 python `euler_delay` 的索引语义一致（不使用插值）。`T` 控制
状态与时间向量的数值类型。
"""
function euler_delay(f, x0, p, h, n_steps, tau; history_value=0.5, T=Float64)
    x = Vector{T}(undef, n_steps)
    v = T(x0)
    hT, tauT, hvalT = T(h), T(tau), T(history_value)
    lag = round(Int, tau / h)
    for i in 1:n_steps
        x[i] = v
        t = (i - 1) * hT
        x_tau = t <= tauT ? hvalT : (i - lag < 1 ? hvalT : x[i - lag])
        v = v + hT * f(v, x_tau, p, t)
    end
    return x
end

"""经典 RK4 单步：`u → u(t + h)`，`f` 形如 `f(u, p, t)`。"""
function rk4_step(f, u, p, t, h)
    k1 = f(u, p, t)
    k2 = f(u .+ (h / 2) .* k1, p, t + h / 2)
    k3 = f(u .+ (h / 2) .* k2, p, t + h / 2)
    k4 = f(u .+ h .* k3, p, t + h)
    return u .+ (h / 6) .* (k1 .+ 2k2 .+ 2k3 .+ k4)
end

"""显式 Euler 单步：与 `euler_fixed` 的递推式逐字一致。"""
euler_step(f, u, p, t, h) = u .+ h .* f(u, p, t)

"""
    solve_traj(f, u0, p, tspan, n_points=5000; stepper=rk4_step, T=Float64) -> (traj, ts)

定步长生产求解器，对应 python 侧 `solve_ivp(..., dense_output=True)` 后在
`linspace` 上取值。`traj` 为 `dim × n_points`。默认 RK4 + `Float64`，与
python 基线一致；`stepper` 可选 `euler_step` 等自定义单步函数，`T` 控制
状态与时间向量的数值类型（如 `BigFloat`）。刚性/自适应场景需另引入微分方程库。
"""
function solve_traj(f, u0, p, tspan, n_points=5000; stepper=rk4_step, T=Float64)
    u = [T(x) for x in vec(u0)]
    ts = collect(range(T(tspan[1]), T(tspan[2]); length=n_points))
    traj = Matrix{T}(undef, length(u), n_points)
    for i in 1:n_points
        traj[:, i] = u
        if i < n_points
            t, h = ts[i], ts[i + 1] - ts[i]
            u = stepper(f, u, p, t, h)
        end
    end
    return traj, ts
end
