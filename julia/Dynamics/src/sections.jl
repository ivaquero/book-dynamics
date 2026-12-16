# 周期判据与延迟系统工具
#
# 正文第 12 章（时滞 LV 的倍周期级联）与第 8 章（Lorenz 周期窗口）都强调同一件事：
# "几条环"不能靠肉眼看相平面，要先把轨线压成 Poincaré 截面序列，再求该序列的最小重复
# 平移。本文件把这两步固化成 API，测试基线见 test/baselines/ch08.jl、ch12.jl。
#
# 注意延迟系统的右端函数签名是 `f(u, ud, p)`（`ud` 为 t - lag*dt 时刻的状态），
# 与连续系统的 `f(u, p, t)` 不同，故与积分器一并单列于此。

"""
    lv_gestation(u, ud, p) -> Vector

时滞 Lotka–Volterra 捕食者妊娠模型（正文第 12 章）的右端

```math
\\dot x(t) = x(t)\\,(r_1 - a_{11}x_\\tau - a_{12}y_\\tau),\\quad
\\dot y(t) = y(t)\\,(-r_2 + a_{21}x_\\tau - a_{22}y_\\tau)
```

`p` 取 `(r1, r2, a11, a12, a21, a22)`，延迟 `τ = lag * dt` 由调用方在 `ud` 处给出。
"""
function lv_gestation(u, ud, p)
    x, y = u
    xd, yd = ud
    return [x * (p.r1 - p.a11 * xd - p.a12 * yd),
            y * (-p.r2 + p.a21 * xd - p.a22 * yd)]
end

"""
    dde_rk4(f, u0, p, dt, n_steps, lag; history = u0, T = Float64) -> Matrix

二维（或一般维）延迟方程 `du/dt = f(u(t), u(t - lag*dt), p)` 的定步长 RK4 步段法。
历史段取常向量 `history`；延迟量在 RK 的半步处取相邻两个历史网格点的均值（线性插值），
与 `julia/ch12/ch12_lv_delay.jl` 的做法逐字一致，故本函数与成图脚本同源。

返回 `dim × (n_steps + lag + 1)` 矩阵，第 `j` 列对应时刻 `t_j = (j - lag - 1) * dt`；
前 `lag + 1` 列为历史段。要求 `lag` 为整数，即 `τ` 是 `dt` 的整数倍。
`T` 控制状态矩阵的数值类型（如 `BigFloat`），与 `solve_traj` 的约定一致。
"""
function dde_rk4(f, u0, p, dt, n_steps, lag; history = u0, T = Float64)
    lag >= 0 || throw(ArgumentError("lag 必须是非负整数（τ = lag*dt）"))
    hist = [T(x) for x in vec(history)]
    dim = length(vec(u0))
    m = n_steps + lag + 1
    U = Matrix{T}(undef, dim, m)
    U[:, 1:lag+1] .= hist
    dtT, hT = T(dt), T(dt) / 2
    for n in 0:n_steps-1
        cn = n + lag + 1
        u_cur = U[:, cn]
        lag0 = U[:, n + 1]
        lag1 = T(0.5) .* (U[:, n + 1] .+ U[:, n + 2])
        lag2 = U[:, n + 2]
        k1 = f(u_cur, lag0, p)
        k2 = f(u_cur .+ hT .* k1, lag1, p)
        k3 = f(u_cur .+ hT .* k2, lag1, p)
        k4 = f(u_cur .+ dtT .* k3, lag2, p)
        U[:, cn + 1] = u_cur .+ (dtT / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    end
    return U
end

"""
    crossings(times, carrier, tracked, level) -> (t_cross, vals)

`carrier` 序列**上穿** `level` 的事件表：返回插值后的穿越时刻与同一时刻 `tracked`
序列的插值值，即 Poincaré 截面上的点。下穿不计。
"""
function crossings(times, carrier, tracked, level)
    t_cross = Float64[]
    vals = Float64[]
    @inbounds for i in eachindex(carrier)
        i == lastindex(carrier) && break
        c1, c2 = carrier[i], carrier[i + 1]
        if c1 < level <= c2
            th = (level - c1) / (c2 - c1)
            push!(t_cross, times[i] + th * (times[i + 1] - times[i]))
            push!(vals, tracked[i] + th * (tracked[i + 1] - tracked[i]))
        end
    end
    return t_cross, vals
end

"""
    section_period(s; tol=1e-4, max_period=64) -> Int

截面序列 `s` 的最小重复平移：满足 `max_i |s[i+p] - s[i]| <= tol * max(spread, 1)`
的最小正整数 `p`，即 Poincaré 映射的周期。`s` 为空返回 `-1`；在 `max_period` 内
找不到重复（混沌带或暂态过长）返回 `0`。
"""
function section_period(s; tol = 1e-4, max_period = 64)
    isempty(s) && return -1
    tt = tol * max(maximum(s) - minimum(s), 1.0)
    n = length(s)
    for p in 1:min(max_period, div(n, 6))
        ok = true
        @inbounds for i in firstindex(s):(lastindex(s) - p)
            if abs(s[i + p] - s[i]) > tt
                ok = false
                break
            end
        end
        ok && return p
    end
    return 0
end

"""
    cluster_means(s; tol=1e-3) -> Vector{Float64}

把截面值按升序聚成簇（相邻间隙超过 `tol * max(spread, 1)` 即断簇），返回每簇均值。
长度即截面上的相异点数，与 `section_period` 互为校验：前者数点、后者验顺序。
"""
function cluster_means(s; tol = 1e-3)
    isempty(s) && return Float64[]
    v = sort(collect(s))
    tt = tol * max(v[end] - v[1], 1.0)
    out = Float64[]
    cluster = [v[1]]
    for w in v[2:end]
        if w - cluster[end] > tt
            push!(out, sum(cluster) / length(cluster))
            cluster = [w]
        else
            push!(cluster, w)
        end
    end
    push!(out, sum(cluster) / length(cluster))
    return out
end

"""
    local_maxima(times, v) -> (t_max, v_max)

序列 `v` 的局部极大（`v[i] > v[i-1] && v[i] >= v[i+1]`）及其时刻。
对 Lorenz 系统取 `v = z`，每个叶瓣绕圈贡献一个极大值，故"每周期圈数 =
局部极大点数 / 周期数"，这是分岔图里"周期 3"一说的计数口径。
"""
function local_maxima(times, v)
    tm = Float64[]
    vm = Float64[]
    @inbounds for i in (firstindex(v) + 1):(lastindex(v) - 1)
        if v[i] > v[i - 1] && v[i] >= v[i + 1]
            push!(tm, times[i])
            push!(vm, v[i])
        end
    end
    return tm, vm
end
