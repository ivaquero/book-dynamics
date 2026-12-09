# 教学性数值积分器（对应 python/dynamics/integrators.py）。
# 与书正文算法逐行对应，刻意不代理给 DifferentialEquations。

"""
    euler_fixed(f, u0, p, h, n_steps; t0=0.0) -> (traj, times)

定步长显式 Euler。`f::Function` 形如 `f(u, p, t)`。
`traj` 为 `dim × n_steps` 矩阵，第 i 列为第 i 步开始时的状态（与
python 侧 traj 的第 i 行转置对应）；`times` 逐步累加，与 python 侧
`t += step_size` 的浮点行为一致。
"""
function euler_fixed(f, u0, p, h, n_steps; t0=0.0)
    u = [Float64(x) for x in vec(u0)]
    dim = length(u)
    traj = Matrix{Float64}(undef, dim, n_steps)
    times = Vector{Float64}(undef, n_steps)
    t = Float64(t0)
    for i in 1:n_steps
        traj[:, i] = u
        times[i] = t
        du = f(u, p, t)
        u = u + h .* du
        t = t + h
    end
    return traj, times
end

"""
    euler_delay(f, x0, p, h, n_steps, tau; history_value=0.5) -> x

定步长显式 Euler 求解标量延迟方程。`f(x, x_tau, p, t)` 为右端；`t <= tau` 时
取常数历史值，与 python `euler_delay` 的索引语义一致（不使用插值）。
"""
function euler_delay(f, x0, p, h, n_steps, tau; history_value=0.5)
    x = Vector{Float64}(undef, n_steps)
    v = Float64(x0)
    lag = round(Int, tau / h)
    for i in 1:n_steps
        x[i] = v
        t = (i - 1) * h
        x_tau = t <= tau ? history_value : (i - lag < 1 ? history_value : x[i - lag])
        v = v + h * f(v, x_tau, p, t)
    end
    return x
end

# TODO: euler, runge_kutta4

"""
    solve_traj(f, u0, p, tspan, n_points=5000) -> (traj, ts)

定步长 RK4 生产求解器，对应 python 侧 `solve_ivp(..., dense_output=True)` 后
在 `linspace` 上取值。`traj` 为 `dim × n_points`。本书各系统时间尺度温和，
经典 RK4 足够；需要刚性/自适应场景（后续章）再引入微分方程库。
"""
function solve_traj(f, u0, p, tspan, n_points=5000)
    u = [Float64(x) for x in vec(u0)]
    ts = [range(tspan[1], tspan[2]; length=n_points)...]
    traj = Matrix{Float64}(undef, length(u), n_points)
    for i in 1:n_points
        traj[:, i] = u
        if i < n_points
            t, h = ts[i], ts[i + 1] - ts[i]
            k1 = f(u, p, t)
            k2 = f(u .+ (h / 2) .* k1, p, t + h / 2)
            k3 = f(u .+ (h / 2) .* k2, p, t + h / 2)
            k4 = f(u .+ h .* k3, p, t + h)
            u = u .+ (h / 6) .* (k1 .+ 2k2 .+ 2k3 .+ k4)
        end
    end
    return traj, ts
end
