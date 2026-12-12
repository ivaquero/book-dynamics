# 分形集合生成器

using Random

"""Mandelbrot / Julia 集合的逃逸计数网格，返回 `(X, Y, Q)`。
"""
function complex_set(num_iter::Integer, n_points::Integer, X0; fractal="Mandelbrot")
    xs = [X0[1] + (X0[2] - X0[1]) * i / (n_points - 1) for i in 0:(n_points-1)]
    ys = [X0[3] + (X0[4] - X0[3]) * j / (n_points - 1) for j in 0:(n_points-1)]
    Q = zeros(Float64, n_points, n_points)
    julia_const = complex(-0.835, -0.2321)
    for j in 1:n_points, i in 1:n_points
        c = complex(xs[i], ys[j])
        z = c
        for _ in 1:num_iter
            isfinite(abs(z)) || break
            Q[j, i] += 1
            z = fractal == "Julia" ? z^2 + julia_const : z^2 + c
        end
    end
    return xs, ys, Q
end

"""Julia 集合：`J[ix, iy] = 迭代次数 / max_iter`，对应 python julia_set。"""
function julia_set(C; x_res=200, y_res=200, xmin=-1.5, xmax=1.5,
    ymin=-1.5, ymax=1.5, z_abs_max=10, max_iter=1000)
    J = zeros(Float64, x_res, y_res)
    width, height = xmax - xmin, ymax - ymin
    for ix in 1:x_res, iy in 1:y_res
        z = complex((ix - 1) / x_res * width + xmin,
            (iy - 1) / y_res * height + ymin)
        iteration = 0
        while abs(z) <= z_abs_max && iteration < max_iter
            z = z^2 + C
            iteration += 1
        end
        J[ix, iy] = iteration / max_iter
    end
    return J
end

# ---------------------------------------------------------------- 分形曲线 --

"""Koch 曲线的海龟命令：`:move` 前进给定步长，`:turn` 按度数转向。"""
function koch_cmds(size::Real, n::Integer)
    n == 0 && return Tuple{Symbol,Float64}[(:move, Float64(size))]
    cmds = Tuple{Symbol,Float64}[]
    for angle in (0, 60, -120, 60)
        push!(cmds, (:turn, Float64(angle)))
        append!(cmds, koch_cmds(size / 3, n - 1))
    end
    return cmds
end

"""从 `start` 依次执行海龟命令，返回访问过的 `(x, y)` 点列。"""
function turtle_walk(cmds, start; heading::Real=0.0)
    x, y = Float64(start[1]), Float64(start[2])
    h = Float64(heading)
    pts = [(x, y)]
    for (kind, val) in cmds
        if kind == :turn
            h = mod(h + val, 360)
        else
            r = deg2rad(h)
            x += val * cos(r)
            y += val * sin(r)
            push!(pts, (x, y))
        end
    end
    return pts
end

"""三段 Koch 曲线首尾相接构成雪花的命令序列。"""
function snowflake_cmds(size::Real, n::Integer)
    cmds = Tuple{Symbol,Float64}[]
    for _ in 1:3
        append!(cmds, koch_cmds(size, n))
        push!(cmds, (:turn, -120.0))
    end
    return cmds
end

"""递归四分方格：返回 `(x, y, side, level)`，父方格保留在结果中。"""
function sierpinski_squares(x::Real, y::Real, length::Real, level::Integer)
    T = NamedTuple{(:x, :y, :side, :level),Tuple{Float64,Float64,Float64,Int}}
    acc = T[]
    push!(acc, (x=Float64(x), y=Float64(y), side=Float64(length), level=Int(level)))
    level == 0 && return acc
    append!(acc, sierpinski_squares(x + length, y, length / 2, level - 1))
    append!(acc, sierpinski_squares(x + length, y + length, length / 2, level - 1))
    append!(acc, sierpinski_squares(x, y + length, length / 2, level - 1))
    return acc
end

"""递归三角筛：返回 `(vertices, level)`，每层三个顶点各取两条边的中点。"""
function sierpinski_triangles(points, level::Integer)
    pts = [(Float64(p[1]), Float64(p[2])) for p in points]
    acc = Tuple{Vector{Tuple{Float64,Float64}},Int}[]
    push!(acc, (pts, Int(level)))
    level == 0 && return acc
    mid(p, q) = ((p[1] + q[1]) / 2, (p[2] + q[2]) / 2)
    m01, m02, m12 = mid(pts[1], pts[2]), mid(pts[1], pts[3]), mid(pts[2], pts[3])
    append!(acc, sierpinski_triangles([pts[1], m01, m02], level - 1))
    append!(acc, sierpinski_triangles([pts[2], m01, m12], level - 1))
    append!(acc, sierpinski_triangles([pts[3], m12, m02], level - 1))
    return acc
end

# Barnsley 蕨的四条仿射映射与抽取概率（顺序与概率一一对应）
const _FERN_MAPS = (
    (x, y) -> (0.85x + 0.04y, -0.04x + 0.85y + 1.6),
    (x, y) -> (0.20x - 0.26y, 0.23x + 0.22y + 1.6),
    (x, y) -> (-0.15x + 0.28y, 0.26x + 0.24y + 0.44),
    (x, y) -> (0.0, 0.16y),
)
const _FERN_PROBS = (0.85, 0.07, 0.07, 0.01)

"""概率版 IFS 生成 Barnsley 蕨，含初始点，共 `num_points + 1` 个点。"""
function barnsley_fern(num_points::Integer; seed::Integer=1)
    rng = MersenneTwister(seed)
    cum = cumsum(collect(_FERN_PROBS))
    xs = Float64[0.0]
    ys = Float64[0.0]
    x, y = 0.0, 0.0
    for _ in 1:num_points
        k = searchsortedfirst(cum, rand(rng))
        x, y = _FERN_MAPS[k](x, y)
        push!(xs, x)
        push!(ys, y)
    end
    return xs, ys
end

"""二项测度的质量指数 τ(q)、广义维数 D_q 与奇异谱 f(α) 曲线。

沿用 book-probability 的约定：τ 取正号、以 3 为底对数。本书第 11 章正文用
τ 取负号、以 2 为底（τ(0) = −D_0 = −1），两套数值不可直接比较；正文数值
以 `ch11_multifractal.jl` 为准。
"""
function general_dim_curves(; p1::Real=1 / 9, p2::Real=8 / 9, k::Integer=500,
    x_min::Real=-20.0, x_max::Real=20.0, tau_num::Integer=1000, dq_num::Integer=100)
    log3 = log(3.0)
    xq = collect(range(Float64(x_min), Float64(x_max); length=tau_num))
    tau = log.(p1 .^ xq .+ p2 .^ xq) ./ log3
    # q=1 处分母为 0，按左右两段在 0.99 处对接（与绘图脚本一致）
    x1 = collect(range(Float64(x_min), 0.99; length=dq_num))
    x2 = collect(range(0.99, Float64(x_max); length=dq_num))
    dq1 = log.(p1 .^ x1 .+ p2 .^ x1) ./ (log3 .* (1 .- x1))
    dq2 = log.(p2 .^ x2 .+ p1 .^ x2) ./ (log3 .* (1 .- x2))
    invlog3 = log(1 / 3)
    s = 0:(k - 1)
    xa = [(si * log(p1) + (k - si) * log(p2)) / (k * invlog3) for si in s]
    f = [-log(binomial(big(k), big(si))) / (k * invlog3) for si in s]
    return (xq=xq, tau=tau, x1=x1, x2=x2, dq1=dq1, dq2=dq2, xa=xa, f=Float64.(f))
end
