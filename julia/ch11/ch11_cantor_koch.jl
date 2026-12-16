# 第 11 章「分形与维数」配图：康托尔集的构造、Koch 曲线、Koch 岛与框格计数。
# 重点是最后一格——用可闭合多边形的 shoelace 公式实测 Koch 岛的面积与周长，
# 验证"周长趋于无穷而面积趋于 2"这对反直觉的闭式结果（正文给出推导）；
# 再用框格计数在有限阶 Koch 曲线上证维数，并显示它在小尺度上如何崩溃。
# 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch11/ch11_cantor_koch.jl
# 输出：images/fractal-cantor-koch.png

using CairoMakie
using Dynamics
using Printf
using LinearAlgebra

const NAME = "fractal-cantor-koch"
const FIGSIZE = (700, 600)
const DEPTH = 6                  # Koch 曲线的构造阶数（最小段长 3 的 -6 次方）

"Koch 生成元：一段换四段，凸起为 60° 折角（等边三角形的两边）"
function koch!(seg::Vector{Point2d}, depth::Int, s::Real)
    c, sn = cos(π / 3), sin(π / 3)
    rot(v) = Point2d(c * v[1] - s * sn * v[2], s * sn * v[1] + c * v[2])
    for _ in 1:depth
        out = Point2d[seg[1]]
        for i in firstindex(seg):(lastindex(seg) - 1)
            a, b = seg[i], seg[i + 1]
            v = (b - a) / 3
            append!(out, [a + v, a + v + rot(v), a + v + v, b])
        end
        seg = out
    end
    return seg
end

"Minkowski 生成元：一段换五段，凸起为正方形（每段仍取原段的 1/3）"
function mink!(seg::Vector{Point2d}, depth::Int, s::Real)
    for _ in 1:depth
        out = Point2d[seg[1]]
        for i in firstindex(seg):(lastindex(seg) - 1)
            a, b = seg[i], seg[i + 1]
            v = (b - a) / 3
            n = Point2d(s * (-v[2]), s * v[1])
            append!(out, [a + v, a + v + n, a + v + v + n, a + v + v, b])
        end
        seg = out
    end
    return seg
end

"折线长度（欧氏逐段求和）"
polylength(seg) = sum(norm(seg[i + 1] - seg[i]) for i in firstindex(seg):(lastindex(seg) - 1))

"简单多边形面积：shoelace 公式，取绝对值"
function polyarea(poly)
    a = 0.0
    for i in firstindex(poly):(lastindex(poly) - 1)
        j = i + 1
        a += poly[i][1] * poly[j][2] - poly[j][1] * poly[i][2]
    end
    return abs(a) / 2
end

"康托尔集第 k 阶的剩余区间"
function cantor(k::Int)
    iv = [(0.0, 1.0)]
    for _ in 1:k
        nv = Tuple{Float64, Float64}[]
        for (a, b) in iv
            t = (b - a) / 3
            push!(nv, (a, a + t), (b - t, b))
        end
        iv = nv
    end
    return iv
end

"对折线做框格计数：沿曲线按不超过格子 1/3 的步长采样，统计被击中的格子数"
function boxcount(seg::Vector{Point2d}, n::Integer)
    hit = falses(n, n)
    for i in firstindex(seg):(lastindex(seg) - 1)
        a, b = seg[i], seg[i + 1]
        len = norm(b - a)
        m = max(2, ceil(Int, len * 3n))
        for t in range(0.0, 1.0; length=m)
            p = a .+ t .* (b .- a)
            u = min(n, max(1, floor(Int, p[1] * n) + 1))
            v = min(n, max(1, floor(Int, p[2] * n) + 1))
            hit[u, v] = true
        end
    end
    return count(hit)
end

"双对数最小二乘拟合：返回 (斜率, 截距, 皮尔逊 r)"
function loglogfit(xs::AbstractVector{<:Real}, ys::AbstractVector{<:Real})
    u = -log.(Float64.(xs))         # ln(1/l)
    v = log.(Float64.(ys))          # ln N
    n = length(u)
    mu = sum(u) / n
    mv = sum(v) / n
    suu = sum(x -> (x - mu)^2, u)
    svv = sum(y -> (y - mv)^2, v)
    suv = sum((x - mu) * (y - mv) for (x, y) in zip(u, v))
    slope = suv / suu
    r = suv / sqrt(suu * svv)
    return slope, mv - slope * mu, r
end

function main()
    book_theme!()
    println("── 康托尔集：每步去掉中间三分之一 ──")
    for k in 0:4
        iv = cantor(k)
        measure = sum(x[2] - x[1] for x in iv)
        println("  第 $k 步：区间 $(2^k) 个，总长度 $(round(measure; digits=5))（闭式 (2/3)^$k = $(round((2 / 3)^k; digits=5))），维数 D = ln 2 / ln 3 = 0.6309")
    end
    println("  4/7 的三进制为循环 0.120102…，含数字 1，故 4/7 不属于康托尔集")
    println("── Koch 曲线（生成元 4 段，比例 1/3）──")
    curve = koch!(Point2d[(0.0, 0.0), (1.0, 0.0)], DEPTH, +1)
    @printf "  第 %d 阶：段数 %d，每段长 3^-6 = %.5f，实测长度 %.5f（闭式 (4/3)^6 = %.5f）\n" DEPTH length(curve)-1 3.0^-DEPTH polylength(curve) (4 / 3)^DEPTH
    @printf "  相似维数 D = ln 4 / ln 3 = %.4f\n" log(4) / log(3)

    println("── Koch 岛（正方形每边换成 5 段凸出，面积→2 而周长→∞）──")
    sq = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]
    for k in 0:5
        poly = Point2d[(a, b) for (a, b) in sq]
        poly = mink!(poly, k, -1)
        A, P = polyarea(poly), polylength(poly)
        Aexact = 1 + (4 / 5) * sum((5 / 9)^i for i in 1:k; init=0.0)
        @printf "  第 %d 阶：面积实测 %.5f（闭式 %.5f），周长实测 %.4f（闭式 4·(5/3)^%d = %.4f）\n" k A Aexact P k 4 * (5 / 3)^k
    end
    @printf "  面积上限闭式 1 + 4/9 + 5/9 = %.4f，相似维数 D = ln 5 / ln 3 = %.4f\n" 2.0 log(5) / log(3)

    println("── 框格计数（有限阶 Koch 曲线，第 $(DEPTH) 阶）──")
    ns = [12, 15, 18, 24, 38, 44, 72, 108]
    ls = Float64[]
    Ns = Int[]
    for n in ns
        push!(ls, 1 / n)
        push!(Ns, boxcount(curve, n))
        @printf "  l = 1/%3d → N(l) = %5d\n" n Ns[end]
    end
    slope, inter, r = loglogfit(ls, Ns)
    @printf "  全部点拟合：斜率 %.4f，截距 %.4f，r = %.4f\n" slope inter r
    sub = findall(n -> n <= 44, ns)
    s2, i2, r2 = loglogfit(ls[sub], Float64.(Ns[sub]))
    @printf "  仅取 l>=1/44（复现笔记量程）：斜率 %.4f，r = %.4f\n" s2 r2
    s3, i3, r3 = loglogfit(ls[5:end], Float64.(Ns[5:end]))
    @printf "  仅取最细四档：斜率 %.4f，r = %.4f（有限阶使小尺度端偏离）\n" s3 r3
    println("  最小段长 3^-6 = $(round(3.0^-DEPTH; digits=5))，格子数接近该尺度时计数退化为 1，方法崩溃")

    fig = Figure(size=FIGSIZE)
    ax1 = Axis(fig[1, 1]; title=L"\mathrm{Cantor},\ k = 4", ylabel="stage",
        xlabel=L"x", xticks=0:0.25:1)
    ylims!(ax1, -0.7, 4.7)
    for k in 0:4
        for (a, b) in cantor(k)
            lines!(ax1, [a, b], fill(Float64(k), 2); linewidth=4.5)
        end
    end
    ax2 = Axis(fig[1, 2]; title=L"\mathrm{Koch\ curve},\ k = 6",
        xlabel=L"x", ylabel=L"y")
    lines!(ax2, Point2d.(getindex.(curve, 1), getindex.(curve, 2)); linewidth=0.9)
    xlims!(ax2, -0.02, 1.02)
    ylims!(ax2, -0.1, 0.42)
    ax3 = Axis(fig[2, 1]; title=L"\mathrm{Koch\ island},\ k = 4",
        xlabel=L"x", ylabel=L"y")
    poly = mink!(Point2d[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)], 4, -1)
    lines!(ax3, poly; linewidth=0.9)
    xlims!(ax3, -0.3, 1.3)
    ylims!(ax3, -0.3, 1.3)
    ax4 = Axis(fig[2, 2]; title="box counting", xlabel=L"\ln(1/\ell)", ylabel=L"\ln N(\ell)")
    scatter!(ax4, -log.(ls), log.(Float64.(Ns)); markersize=7, color=:black)
    xx = LinRange(minimum(-log.(ls)), maximum(-log.(ls)), 20)
    lines!(ax4, xx, inter .+ slope .* xx; linewidth=1.3)
    lines!(ax4, xx, i2 .+ s2 .* xx; linewidth=1.0, linestyle=:dash)
    ref = log(4) / log(3)
    lines!(ax4, xx, (i2 + 0.45) .+ ref .* xx; linewidth=1.0, linestyle=:dot)
    text!(ax4, 2.62, 6.05; text="all fit   $(round(slope; digits=3))", fontsize=9)
    text!(ax4, 2.62, 5.65; text="coarse    $(round(s2; digits=3))", fontsize=9)
    text!(ax4, 2.62, 5.25; text="exact     $(round(ref; digits=3))", fontsize=9)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
