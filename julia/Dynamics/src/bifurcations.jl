# 分岔分析工具
# python 侧的 pillar 属于绘图原语，移植时归入 plotting.jl。

"""带捕获的 Logistic 增长：`X(1-X) - hX/(a+X)`。"""
logistic(X, h, a) = X .* (1 .- X) .- h .* X ./ (a .+ X)

"""Budworm 模型：`rX(1-X/k) - X²/(1+X²)`。"""
budworm(X, k, r) = r .* X .* (1 .- X ./ k) .- X .^ 2 ./ (1 .+ X .^ 2)

"""Hopf 规范形，`p = (mu=,)`；状态顺序 `(x, y)`。"""
function hopf(u, p, t)
    x, y = u
    return [y .+ p.mu .* x .- x .* y .^ 2, p.mu .* y .- x .- y .^ 3]
end
hopf(u, t) = hopf(u, DEFAULT_PARAMS.hopf, t)

"""SNIC 规范形，`p = (mu=,)`；状态顺序 `(x, y)`。"""
function snic(u, p, t)
    x, y = u
    r2 = x .^ 2 .+ y .^ 2
    return [x .* (1 .- r2) .- y .* (1 .+ p.mu .+ x),
            y .* (1 .- r2) .+ x .* (1 .+ p.mu .+ x)]
end
snic(u, t) = snic(u, DEFAULT_PARAMS.snic, t)

"""舆论动力学：`(1-X)e^{aX} - (1+X)e^{-aX}`。"""
opinion(X, a) = (1 .- X) .* exp.(a .* X) .- (1 .+ X) .* exp.(-a .* X)

"""Lac 操纵子：`(a+X²)/(1+X²) - rX`。"""
lac(X, a, r) = (a .+ X .^ 2) ./ (1 .+ X .^ 2) .- r .* X

"""Allee 效应：`0.1 X (1-X/1000)(X/a-1)`。"""
allee(X, a) = 0.1 .* X .* (1 .- X ./ 1000) .* (X ./ a .- 1)

"""按 python 侧规则测试平衡点稳定性：施加扰动后作 100 步 Euler。"""
function stability(x_init, f, args...; perturbation=0.01, time_interval=0.01, iterations=100)
    x = x_init + perturbation
    for _ in 1:iterations
        x += time_interval * f(x, args...)
    end
    return abs(x - x_init) <= perturbation
end

_unique_near(vals; tol=1e-9) = [v for (i, v) in enumerate(vals)
                                if all(abs(v - w) > tol for w in vals[1:(i - 1)])]

"""三次（或退化的一次/二次）多项式的不同实根，按升序返回。"""
function cubic_real_roots(a3, a2, a1, a0; tol=1e-9)
    if abs(a3) < tol
        if abs(a2) < tol
            return abs(a1) < tol ? Float64[] : [-a0 / a1]
        end
        Δ = a1^2 - 4 * a2 * a0
        Δ < 0 && return Float64[]
        s = sqrt(Δ)
        return sort!(_unique_near([(-a1 + s) / (2 * a2), (-a1 - s) / (2 * a2)]; tol))
    end
    C = [0.0 0.0 -a0 / a3; 1.0 0.0 -a1 / a3; 0.0 1.0 -a2 / a3]
    out = Float64[]
    for z in eigvals(C)
        if abs(imag(z)) < 1e-7
            v = real(z)
            if all(abs(v - x) > tol for x in out)
                push!(out, v)
            end
        end
    end
    return sort!(out)
end

"""`X(1-X)-hX/(a+X)=0` 的不同实根个数，复现 sympy(real=True) 的计数。
注意 a=0 时 sympy 化简会消去因子 X，故 X=0 不再是解。"""
function count_logistic_roots(h, a)
    h == 0 && return 2
    n = a == 0 ? 0 : 1  # X=0 是否为解
    Δ = (1 - a)^2 + 4 * (a - h)
    if Δ > 0
        s = sqrt(Δ)
        for r in (((1 - a) + s) / 2, ((1 - a) - s) / 2)
            abs(r) > 1e-12 && (n += 1)
        end
    elseif Δ == 0
        abs((1 - a) / 2) > 1e-12 && (n += 1)
    end
    return n
end

"""H×A 网格上的实根个数矩阵"""
number_track(H, A) = Float64[count_logistic_roots(h, a) for h in H, a in A]

"""Budworm 模型在 r×k 网格上的稳定/不稳定平衡点。
返回两个 `(ks, rs, xs)` 元组，各元素为 Float64 向量。"""
function track_in_3D(rs, ks)
    stable = (Float64[], Float64[], Float64[])
    unstable = (Float64[], Float64[], Float64[])
    for r in rs, k in ks
        # r(1-X/k) - X/(1+X²) = 0，乘 k(1+X²) 后为三次方程
        roots = cubic_real_roots(-r, r * k, -(r + k), r * k)
        # sympy solve 在三个实根（casus irreducibilis）与无解时返回空列表，
        # python 侧以 [0.0] 兜底；这里复现同一行为以保持图形一致。
        length(roots) != 1 && (roots = [0.0])
        for x in roots
            dest = stability(x, budworm, k, r) ? stable : unstable
            push!(dest[1], k)
            push!(dest[2], r)
            push!(dest[3], x)
        end
    end
    return stable, unstable
end

"""主支 Lambert W 函数 `W₀(z)`（牛顿迭代）。

`z ≥ -1/e` 的实轴上取实根；越过分支点后给负实轴一个正虚部扰动，
用 `W ≈ log z − log log z` 作初值，收敛到 SciPy `lambertw(z, 0)` 的同一支。
"""
function lambertw0(z::Real)
    if z >= -1 / MathConstants.e
        z == -1 / MathConstants.e && return -1.0 + 0.0im
        w = -1 + sqrt(complex(2 * (1 + MathConstants.e * z)))
    else
        w = _lambertw_async(complex(z, 1e-12))
    end
    for _ in 1:100
        f = w * exp(w) - z
        fp = exp(w) * (1 + w)
        wn = w - f / fp
        isapprox(wn, w; rtol=0, atol=1e-13) && return wn
        w = wn
    end
    return w
end

function _lambertw_async(z::Complex)
    L1 = log(z)
    L2 = log(L1)
    return L1 - L2 + L2 / L1
end

"""区间二分法求根：`f(x, args...) = 0`，供分岔图定位平衡点。"""
function bisect(f, lo, hi, args...; tol=1e-12, maxiter=100)
    flo = f(lo, args...)
    for _ in 1:maxiter
        mid = (lo + hi) / 2
        fm = f(mid, args...)
        if abs(fm) < tol || (hi - lo) / 2 < tol
            return mid
        end
        if sign(fm) == sign(flo)
            lo, flo = mid, fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end
