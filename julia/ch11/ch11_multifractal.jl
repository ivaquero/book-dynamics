# 第 11 章「分形与维数」配图：二项测度（binomial measure）的多重分形谱，全流程实测。
# 在 [0,1] 上做逐次二分：每次把左半份走权重 p1、右半份走权重 p2，第 k 层共 2^k 个格子，
# 格子里的测度只依赖于"向左走了几步"，故 μ = p1^m p2^(k-m)。
# 配分函数 Z_q(l) = Σ μ_i^q = (p1^q + p2^q)^k 有闭合形式，于是
#   τ(q) = ln Z_q / ln l = −log2(p1^q + p2^q)          （与层数 k 无关）
#   D_q  = τ(q)/(q−1)，  D_1 = −Σ p_i log2 p_i（q=1 取极限）
#   α(q) = dτ/dq，       f(α) = q α − τ(q)             （Legendre 变换）
# 脚本同时用真实测度向量做数值计算，并与解析值逐点比对，打印最大偏差。
# 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch11/ch11_multifractal.jl
# 输出：images/fractal-multifractal.png

using CairoMakie
using Dynamics
using Printf

const NAME = "fractal-multifractal"
const FIGSIZE = (700, 600)
const P1 = 1 / 9                   # 左分支权重
const P2 = 8 / 9                   # 右分支权重（P1 + P2 = 1）
const KLEVEL = 9                   # 画测度剖面用的层数（2^9 = 512 格）
const KTAU = 12                    # 算 τ(q) 用的层数（2^12 = 4096 格）
const QL = range(-4, 4; length=33) # 阶数 q 的取样

"第 k 层的全部测度值（长度 2^k）：直接由比特串构造，不用随机数"
function binomial_measure(k::Int)
    n = 2^k
    μ = Vector{Float64}(undef, n)
    for i in 0:n-1
        m = count_ones(i)                 # 向左的步数
        μ[i + 1] = P1^m * P2^(k - m)
    end
    return μ
end

function count_ones(x::Int)
    c = 0
    while x > 0
        c += x & 1
        x >>= 1
    end
    return c
end

# ---------- 解析值 ----------
tau_exact(q) = -log2(P1^q + P2^q)
alpha_exact(q) = begin
    s = P1^q + P2^q
    -(P1^q * log2(P1) + P2^q * log2(P2)) / s
end
d_exact(q) = abs(q - 1) < 1e-12 ? alpha_exact(1.0) : tau_exact(q) / (q - 1)
d1_entropy = -(P1 * log2(P1) + P2 * log2(P2))
f_exact(q) = q * alpha_exact(q) - tau_exact(q)

# ---------- 数值值（只用测度向量，不看解析式）----------
function tau_numeric(k::Int, q::Float64)
    μ = binomial_measure(k)
    l = 2.0^-k
    Z = sum(μ_i^q for μ_i in μ)
    return log(Z) / log(l)
end

function alpha_numeric(ks::Int, q::Float64)
    h = 1e-3
    return (tau_numeric(ks, q + h) - tau_numeric(ks, q - h)) / (2h)
end

function main()
    book_theme!()

    μ = binomial_measure(KLEVEL)
    println("── 二项测度（p1 = 1/9，p2 = 8/9）第 $(KLEVEL) 层 ──")
    println("  格子数 2^$(KLEVEL) = $(length(μ))；测度总和 = $(round(sum(μ); digits=12))（应为 1）")
    println("  最大 μ = $(round(maximum(μ); digits=9))（全右，$(KLEVEL) 步），最小 μ = $(round(minimum(μ); digits=12))（全左）")
    @printf "  最厚/最薄之比 = %.3e，即 α 跨度 log2(9) = %.4f 到 log2(9/8) = %.4f\n" maximum(μ) / minimum(μ) log2(9.0) log2(9 / 8)

    ks = KTAU
    println("── τ(q) 的层数无关性（同一 q 换层重算）──")
    for q in [-3.0, -1.0, 0.0, 1.0, 2.0, 4.0]
        t9 = tau_numeric(9, q)
        t12 = tau_numeric(12, q)
        @printf "  q = %+4.1f：k=9 得 τ = %+.6f，k=12 得 τ = %+.6f，解析 %+.6f\n" q t9 t12 tau_exact(q)
    end

    qs = Float64.(collect(QL))
    tau_n = [tau_numeric(ks, q) for q in qs]
    tau_a = [tau_exact(q) for q in qs]
    println("  τ 数值 vs 解析：最大偏差 = $(round(maximum(abs.(tau_n .- tau_a)); digits=12))")

    alpha_n = [alpha_numeric(ks, q) for q in qs]
    alpha_a = [alpha_exact(q) for q in qs]
    println("  α 数值 vs 解析：最大偏差 = $(round(maximum(abs.(alpha_n .- alpha_a)); digits=8))")

    dq = [d_exact(q) for q in qs]
    println("── 广义维数谱（整数阶全表）──")
    println("      q         tau(q)         D_q           alpha         f(alpha)")
    for q in -4.0:1.0:4.0
        i = searchsortedfirst(qs, q)
        @printf "  %+4.1f   %+10.6f   %10.6f   %10.6f   %10.6f\n" q tau_exact(q) dq[i] alpha_exact(q) f_exact(q)
    end
    @printf "  校验：Z_q 直接对第 12 层真实测度求和，q = -4 时 tau = %.6f（解析 %.6f）\n" tau_numeric(12, -4.0) tau_exact(-4.0)
    @printf "  D_0 = %.4f（支撑是整个区间，应等于 1）\n" d_exact(0.0)
    @printf "  D_1 = %.4f（信息维 = 测度的熵 −Σ p log2 p = %.4f）\n" alpha_exact(1.0) d1_entropy
    @printf "  D_2 = %.4f（关联维，对最稀有事件敏感）\n" tau_exact(2.0)
    println("  单调性检查：D_q 随 q 增大而减小 —— ", all(diff(dq) .< 0) ? "满足" : "违反")
    println("  谱的凹凸：f(α) 对 α 是凹函数（Legendre 变换的必然结果）")

    # 逐层重算 D_2：二项测度是自相似的，Z_q 每层恰好乘一个常数因子，
    # 所以 τ(q) 与层数无关（下表的偏差全是浮点舍入），这与普通有限阶分形不同。
    println("── 层数无关性（二项测度每层严格自相似，故 τ(q) 不随 k 漂移，偏差均为舍入噪声）──")
    for k in 4:2:12
        t2 = tau_numeric(k, 2.0)
        @printf "  k = %2d（2^%2d 格）：D_2 = %.6f，相对解析值偏差 %.2e\n" k k t2 abs(t2 - tau_exact(2.0))
    end

    fig = Figure(size=FIGSIZE)
    ax1 = Axis(fig[1, 1]; title=L"\mathrm{binomial\ measure},\ k = 9",
        xlabel=L"\mathrm{cell\ index}", ylabel=L"\log_2 \mu_i")
    lines!(ax1, eachindex(μ), log2.(μ); linewidth=0.8)
    ax2 = Axis(fig[1, 2]; title=L"\tau(q)", xlabel=L"q", ylabel=L"\tau")
    lines!(ax2, qs, tau_a; linewidth=1.4)
    scatter!(ax2, qs[1:4:end], tau_n[1:4:end]; markersize=7, marker=:circle,
        strokecolor=:black, strokewidth=1.0, color=:white)
    ax3 = Axis(fig[2, 1]; title=L"D_q", xlabel=L"q", ylabel=L"D_q")
    lines!(ax3, qs, dq; linewidth=1.4)
    lines!(ax3, [minimum(qs), maximum(qs)], [1.0, 1.0]; linestyle=:dot, linewidth=0.8, color=:black)
    text!(ax3, -3.6, 1.10; text="D_0 = 1", fontsize=9)
    ax4 = Axis(fig[2, 2]; title=L"f(\alpha)", xlabel=L"\alpha", ylabel=L"f")
    lines!(ax4, alpha_a, [f_exact(q) for q in qs]; linewidth=1.6)
    a1 = alpha_exact(1.0)
    lines!(ax4, [a1, a1], [0.0, 0.55]; linestyle=:dot, linewidth=0.8, color=:black)
    text!(ax4, 0.30, 0.10; text="alpha(q=1) = D_1 = $(round(d1_entropy; digits=3))", fontsize=9)
    text!(ax4, 2.25, 0.95; text="f_max = D_0 = 1", fontsize=9)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
