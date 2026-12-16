# 第 17 章「沙堆」一节配图：BTW 沙堆的雪崩尺寸分布（自组织临界）。
# 规则：z ∈ {0,1,2,3}，每次随机选一格 +1，凡 z ≥ 4 的格倒落——自身减 4、四个最近邻各 +1，
# 出界的粒子被耗散掉。一场驱动引发的倒落总次数即雪崩尺寸 S。
# 注意：沙堆是守恒＋耗散、事件驱动的模型，倒落只在"越过阈值"的格点上发生，
# 不属于胞自动机，故本脚本不借用 CellularAutomata.jl（同 Langton 蚂蚁一节）。
# 三个尺寸 L=16/32/64 各跑一遍，图上只画 L=64；正文引用的数值来自本脚本的打印输出。
# 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch17/ch17_sandpile.jl
# 输出：images/sandpile-avalanche.png

using CairoMakie
using Dynamics
using Printf
using Random

const SEED = 20261212
const NB = ((1, 0), (-1, 0), (0, 1), (0, -1))
const NAME = "sandpile-avalanche"

"""
从被驱动的格点开始松弛（其余格点此前已稳定），返回本场雪崩的倒落次数。
边界开放：送给界外邻居的粒子直接离开系统（耗散）。
"""
function relax!(z::Matrix{Int}, L::Int, i0::Int, j0::Int)
    toppled = 0
    active = Tuple{Int,Int}[(i0, j0)]
    while !isempty(active)
        nxt = Tuple{Int,Int}[]
        for (i, j) in active
            z[i, j] ≥ 4 || continue
            z[i, j] -= 4
            toppled += 1
            for (di, dj) in NB
                ii, jj = i + di, j + dj
                (1 ≤ ii ≤ L && 1 ≤ jj ≤ L) || continue
                z[ii, jj] += 1
                z[ii, jj] ≥ 4 && push!(nxt, (ii, jj))
            end
            z[i, j] ≥ 4 && push!(nxt, (i, j))
        end
        active = nxt
    end
    return toppled
end

"跑一个 L×L 的沙堆，返回（雪崩尺寸向量, 末态平均堆高）"
function run_sp(L::Int, grains::Int, burn::Int, seed::Int)
    rng = MersenneTwister(seed)
    z = zeros(Int, L, L)
    sizes = Int[]
    for g in 1:grains
        i, j = rand(rng, 1:L), rand(rng, 1:L)
        z[i, j] += 1
        n = relax!(z, L, i, j)
        g > burn && n > 0 && push!(sizes, n)
    end
    return sizes, sum(z) / L / L
end

"y = a x^b 的指数 b（对数坐标最小二乘）"
function logfit(x::AbstractVector, y::AbstractVector)
    mx, my = sum(x) / length(x), sum(y) / length(y)
    return sum((x .- mx) .* (y .- my)) / sum((x .- mx) .^ 2), my - mx * (sum((x .- mx) .* (y .- my)) / sum((x .- mx) .^ 2))
end

"累积分布 P(S ≥ s) 在中段幂律区间的指数 τ_size"
function tau_size(sizes::Vector{Int}, L::Int)
    s = sort(sizes)
    ns = length(s)
    grid = exp10.(range(log10(4), log10(L^2 / 6); length = 16))
    xs, ys = Float64[], Float64[]
    for e in grid
        k = searchsortedfirst(s, e)
        p = (ns - k + 1) / ns
        (0 < p < 1) && (push!(xs, log(e)); push!(ys, log(p)))
    end
    length(xs) < 4 && return NaN, 0.0, 0.0
    b, _ = logfit(xs, ys)
    return -b + 1, exp(xs[1]), exp(xs[end])
end

function main()
    book_theme!()
    println("── 三个尺寸的对照（同一套代码，只是 L 与投沙量改变）──")
    local L64, sizes64, rho64
    for (L, grains, burn) in ((16, 120_000, 20_000), (32, 250_000, 40_000), (64, 400_000, 40_000))
        sizes, rho = run_sp(L, grains, burn, SEED)
        τ, lo, hi = tau_size(sizes, L)
        s = sort(sizes); ns = length(s)
        i50, i90, i99 = firstindex(s) + (lastindex(s) - firstindex(s)) ÷ 2,
                       firstindex(s) + (lastindex(s) - firstindex(s)) * 9 ÷ 10,
                       firstindex(s) + (lastindex(s) - firstindex(s)) * 99 ÷ 100
        @printf "L=%-3d 投沙 %6d：雪崩 %6d 场，ρ = %.4f，⟨S⟩ = %6.2f，最大 S = %5d\n" L grains ns rho (sum(sizes)/ns) maximum(sizes)
        @printf "      P(S=1) = %.4f，P(S≥50) = %.4f，中位数 = %d，0.9 分位 = %d，0.99 分位 = %d\n" (count(==(1), sizes)/ns) (count(≥(50), sizes)/ns) s[i50] s[i90] s[i99]
        @printf "      拟合区间 s ∈ [4, %.0f] → τ_size = %.3f\n" (L^2 / 6) τ
        if L == 64
            sizes64 = sizes
            rho64 = rho
            L64 = L
        end
    end

    s = sort(sizes64)
    ns = length(s)
    println("\n── 成图用的 L=64 数据（ρ = $(round(rho64; digits=4))，共 $ns 场雪崩）──")
    τ, lo, hi = tau_size(sizes64, L64)
    grid = exp10.(range(log10(4), log10(L64^2 / 6); length = 16))
    xs, ys = Float64[], Float64[]
    for e in grid
        k = searchsortedfirst(s, e)
        p = (ns - k + 1) / ns
        (0 < p < 1) && (push!(xs, log(e)); push!(ys, log(p)))
    end
    a, b0 = logfit(xs, ys)
    x0, x1 = exp(xs[1]), exp(xs[end])

    fig = Figure(size=(760, 300))
    ax1 = Axis(fig[1, 1]; xscale=log10, yscale=log10,
        xlabel="avalanche size s (topplings)", ylabel=L"P(S \geq s)",
        title="cumulative distribution (L=64)")
    lines!(ax1, exp.(xs), exp.(ys); color=:navy, linewidth=1.3, label="simulation (L=64)")
    scatter!(ax1, exp.(xs), exp.(ys); color=:navy, markersize=5)
    lines!(ax1, [x0, x1], [exp(b0 + a*log(x0)), exp(b0 + a*log(x1))];
        color=:red, linestyle=:dash, linewidth=1.1, label="fit slope $(round(a; digits=3))")
    axislegend(ax1; position=:lb, fontsize=9)

    ax2 = Axis(fig[1, 2]; xscale=log10, yscale=log10,
        xlabel="avalanche size s", ylabel="density p(s)", title="same data, probability density")
    edges = exp10.(range(0, log10(maximum(sizes64) + 1); length = 22))
    centers = sqrt.(edges[1:end-1] .* edges[2:end])
    counts = [count(x -> lo ≤ x < hi, sizes64) for (lo, hi) in zip(edges[1:end-1], edges[2:end])]
    dens = counts ./ (ns * (edges[2:end] .- edges[1:end-1]))
    hist!(ax2, sizes64; bins=edges, normalization=:pdf, color=(:navy, 0.55))
    ok = findall(dens .> 0)
    keep = filter(k -> k > 1, ok)                       # 首箱含 S=1 的堆积，不参与拟合
    ap, bp = logfit(log.(centers[keep]), log.(dens[keep]))
    @printf "概率密度直方图自身拟合的斜率 = %.3f（应为 −τ_size ≈ −%.3f；首箱已剔除）\n" ap τ
    lines!(ax2, [x0, x1], [exp(bp) * x0^ap, exp(bp) * x1^ap]; color=:red, linestyle=:dash, linewidth=1.1,
        label="density fit slope $(round(ap; digits=3))")
    axislegend(ax2; position=:lt, fontsize=9)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    @printf "提示：双对数下「一条直线」只是幂律的必要条件，τ_size 对拟合区间、有限尺寸截断（约 L²/2）与更新方式都敏感\n"
    return nothing
end

main()
