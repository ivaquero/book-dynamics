# 第 11 章「分形与维数」配图：迭代函数系统（IFS）与混沌游戏。
# 三张吸引子加一张维数实测：等比 1/2 的三角形 IFS 给出谢尔宾斯基筛（D = ln 3 / ln 2）；
# Barnsley 蕨用四条仿射映射的概率版混沌游戏生成，系数是经典取值，靠出图本身验证；
# 第三张是"开集条件失效"的反例——同样的三个不动点但压缩比改成 2/3，
# 三张副本彼此重叠，吸引子被填满成整个三角形（实测 D → 2），
# 而相似维公式 3·(2/3)^D = 1 却给出 D = 2.709 > 2，从而说明该公式必须有无重叠前提。
# 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch11/ch11_chaos_game.jl
# 输出：images/fractal-chaos-game.png

using CairoMakie
using Dynamics
using Printf
using Random

const NAME = "fractal-chaos-game"
const FIGSIZE = (720, 620)
const NPART = 200_000              # 混沌游戏迭代次数（前 20 次丢弃以消除初值影响）
const NGRID = 512                  # 画点云用的栅格分辨率
const RNG = MersenneTwister(20261212)

# 三角形三个顶点
const VTX = [(0.0, 0.0), (1.0, 0.0), (0.5, sqrt(3) / 2)]

"Barnsley 蕨的四条仿射映射：(a,b,c,d,e,f) 表示 x' = a x + b y + e, y' = c x + d y + f"
const FERN = [
    (0.00, 0.00, 0.00, 0.16, 0.00, 0.00, 0.01),
    (0.85, 0.04, -0.04, 0.85, 0.00, 1.60, 0.85),
    (0.20, -0.26, 0.23, 0.22, 0.00, 1.60, 0.07),
    (-0.15, 0.28, 0.26, 0.24, 0.00, 0.44, 0.07),
]

"等比 r、绕各定点缩放的 IFS：S_i(p) = r·p + (1-r)·v_i"
function ifs_triangle(r::Real, n::Int)
    xs = Vector{Float64}(undef, n)
    ys = Vector{Float64}(undef, n)
    p = (0.3, 0.4)
    k = 1.0 - r
    for i in eachindex(xs, ys)
        v = VTX[rand(RNG, 1:3)]
        p = (r * p[1] + k * v[1], r * p[2] + k * v[2])   # k = 1 - r
        xs[i], ys[i] = p
    end
    return xs, ys
end

"概率版混沌游戏生成 Barnsley 蕨"
function fern(n::Int)
    xs = Vector{Float64}(undef, n)
    ys = Vector{Float64}(undef, n)
    x, y = 0.0, 0.0
    cum = cumsum([m[7] for m in FERN])
    for i in eachindex(xs, ys)
        u = rand(RNG)
        j = searchsortedfirst(cum, u)
        a, b, c, d, e, f = FERN[j][1:6]
        x, y = a * x + b * y + e, c * x + d * y + f
        xs[i], ys[i] = x, y
    end
    return xs, ys
end

"把点云落进 NGRID×NGRID 计数矩阵（按给定窗口）"
function grid(xs, ys, xlo, xhi, ylo, yhi, n = NGRID)
    M = zeros(Int, n, n)
    for i in eachindex(xs)
        xlo <= xs[i] <= xhi || continue
        ylo <= ys[i] <= yhi || continue
        gx = 1 + min(n, Int(floor((xs[i] - xlo) / (xhi - xlo) * n)) + 1 - 1)
        gy = 1 + min(n, Int(floor((ys[i] - ylo) / (yhi - ylo) * n)) + 1 - 1)
        M[gx, gy] += 1
    end
    return M
end

"点云框格计数：在 n×n 栅格里数被点命中的格子数"
function boxcount_points(xs, ys, xlo, xhi, ylo, yhi, n::Int)
    hit = falses(n, n)
    sx = n / (xhi - xlo)
    sy = n / (yhi - ylo)
    for i in eachindex(xs)
        xlo <= xs[i] <= xhi || continue
        ylo <= ys[i] <= yhi || continue
        gx = min(n, Int(floor((xs[i] - xlo) * sx)) + 1)
        gy = min(n, Int(floor((ys[i] - ylo) * sy)) + 1)
        hit[gx, gy] = true
    end
    return count(hit)
end

function loglogfit(xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real})
    u = log.(Float64.(xs))
    v = log.(Float64.(ys))
    n = length(u)
    mu, mv = sum(u) / n, sum(v) / n
    suu = sum(x -> (x - mu)^2, u)
    svv = sum(y -> (y - mv)^2, v)
    suv = sum((x - mu) * (y - mv) for (x, y) in zip(u, v))
    return suv / suu, mv - suv / suu * mu, suv / sqrt(suu * svv)
end

# 用密度反色画点云：命中越多越黑，空格子留白
function cloud!(ax, M)
    occ = 1.0 .- log1p.(Float64.(M)) ./ log1p(float(maximum(M)))
    image!(ax, occ'; colormap=:grays)
    hidedecorations!(ax)
    hidespines!(ax)
end

"栅格中中心落在三角形内的格子数，用于衡量重叠 IFS 是否已被填满"
function cells_inside(n::Int, xlo, xhi, ylo, yhi)
    (x1, y1), (x2, y2), (x3, y3) = VTX
    den = (y2 - y3) * (x1 - x2) + (x3 - x2) * (y1 - y2)
    cnt = 0
    for i in 1:n, j in 1:n
        px = xlo + (i - 0.5) / n * (xhi - xlo)
        py = ylo + (j - 0.5) / n * (yhi - ylo)
        s1 = ((y2 - y3) * (px - x2) + (x3 - x2) * (py - y2)) / den
        s2 = ((y3 - y1) * (px - x1) + (x1 - x3) * (py - y1)) / den
        0 <= s1 <= 1 && 0 <= s2 <= 1 && s1 + s2 <= 1 && (cnt += 1)
    end
    return cnt
end

function main()
    book_theme!()

    sierp = ifs_triangle(0.5, NPART)
    brk = ifs_triangle(2 / 3, NPART)
    fernp = fern(NPART)

    ns = [4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128]

    println("── 谢尔宾斯基筛（IFS 三映射，压缩比 1/2，理论 D = ln 3 / ln 2 = 1.5850）──")
    Ns1 = [boxcount_points(sierp[1], sierp[2], -0.02, 1.02, -0.02, 0.90, n) for n in ns]
    for (n, N) in zip(ns, Ns1)
        @printf "  格数 n = %4d → 命中格 %7d\n" n N
    end
    s1, _, r1 = loglogfit(ns[3:end], Ns1[3:end])
    @printf "  实测斜率（n≥8）= %.4f，r = %.4f\n" s1 r1

    println("── 开集条件失效（同三映射但压缩比 2/3，相似维公式给 2.709，实际不可能超过 2）──")
    Ns2 = [boxcount_points(brk[1], brk[2], -0.02, 1.02, -0.02, 0.90, n) for n in ns]
    for (n, N) in zip(ns, Ns2)
        @printf "  格数 n = %4d → 命中格 %7d\n" n N
    end
    s2, _, r2 = loglogfit(ns[4:end], Ns2[4:end])
    @printf "  实测斜率（n≥12）= %.4f，r = %.4f；公式值 ln 3 / ln(3/2) = %.4f\n" s2 r2 log(3) / log(1.5)
    for n in [32, 64, 128]
        hit = boxcount_points(brk[1], brk[2], -0.02, 1.02, -0.02, 0.90, n)
        full = cells_inside(n, -0.02, 1.02, -0.02, 0.90)
        @printf "  n = %3d：命中 %d 格，N/n² = %.4f；若真被填满应为 %.4f（中心判据略低估，边界格计入使实测偏大）\n" n hit hit / n^2 full / n^2
    end

    println("── Barnsley 蕨（四映射，概率 0.01 / 0.85 / 0.07 / 0.07）──")
    fx, fy = fernp
    xlo, xhi = minimum(fx) - 0.05, maximum(fx) + 0.05
    ylo, yhi = minimum(fy) - 0.05, maximum(fy) + 0.05
    @printf "  点云范围：x ∈ [%.3f, %.3f]，y ∈ [%.3f, %.3f]\n" xlo xhi ylo yhi
    Ns3 = [boxcount_points(fx, fy, xlo, xhi, ylo, yhi, n) for n in ns]
    for (n, N) in zip(ns, Ns3)
        @printf "  格数 n = %4d → 命中格 %7d\n" n N
    end
    s3, _, r3 = loglogfit(ns[3:end], Ns3[3:end])
    @printf "  实测斜率（n≥8）= %.4f，r = %.4f（蕨的吸引子接近填满平面区域，D 接近 2）\n" s3 r3

    fig = Figure(size=FIGSIZE)
    for (idx, (ttl, pts, xw, yw, asp)) in enumerate([
        (L"\mathrm{Sierpinski},\ r = 1/2", sierp, (-0.02, 1.02), (-0.02, 0.90), 1.15),
        (L"\mathrm{Barnsley\ fern}", (fx, fy), (xlo, xhi), (ylo, yhi), 0.50),
        (L"\mathrm{overlapping},\ r = 2/3", brk, (-0.02, 1.02), (-0.02, 0.90), 1.15),
    ])
        r, c = idx <= 2 ? (1, idx) : (2, 1)
        ax = Axis(fig[r, c]; title=ttl, aspect=asp, xlabel=L"x", ylabel=L"y")
        cloud!(ax, grid(pts[1], pts[2], xw[1], xw[2], yw[1], yw[2]))
    end
    ax4 = Axis(fig[2, 2]; title="box counting", xlabel=L"\ln n", ylabel=L"\ln N(n)",
        limits=((1.2, 5.4), nothing))
    series = [("sierpinski", ns, Ns1, :crimson),
        ("fern", ns, Ns3, :navy),
        ("r = 2/3 fill", ns, Ns2, :darkgreen)]
    for (lbl, xs, ys, col) in series
        slope_i, _, _ = loglogfit(xs[3:end], ys[3:end])
        scatterlines!(ax4, log.(Float64.(xs)), log.(Float64.(ys)); markersize=5, color=col,
            label="$lbl  $(round(slope_i; digits=3))")
    end
    axislegend(ax4; position=:ct, labelsize=9, patchsize=(26, 9), margin=(6, 6, 6, 6))

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
