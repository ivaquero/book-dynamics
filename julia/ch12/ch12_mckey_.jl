# 第 12 章：Mackey–Glass 在 (τ, n) 平面上的振荡/收敛分区
# 运行（仓库根目录）：julia --project julia/ch12/ch12_mckey_.jl
# 输出：images/mckey-stability.png
# 与正文 12.x 的解析门槛 τ_c(n) 对应：数值分区（灰度）+ 理论边界（红线）+
# ch12_mckey.jl 所用切线 τ = 0.2（蓝虚线），三线互证。

using CairoMakie
using Dynamics
using Printf

const L = 6.0
const VMAX = 16.0

# 唯一正平衡点：VMAX·X^(n+1) − L·X^n − L = 0，根在 [0.5, 2]，二分求解
function equilibrium(n)
    g = x -> VMAX * x^(n + 1) - L * x^n - L
    lo, hi = 0.5, 2.0
    for _ in 1:80
        mid = (lo + hi) / 2
        if g(lo) * g(mid) <= 0
            hi = mid
        else
            lo = mid
        end
    end
    return (lo + hi) / 2
end

# 正文推导的临界时滞：c0 = L/X*，c1 = n·c0/(1+X*^n)，
# c1 ≤ c0 时对任意 τ 稳定（返回 Inf）；否则 τ_c = arccos(−c0/c1)/√(c1²−c0²)
function tau_c(n)
    xstar = equilibrium(n)
    c0 = L / xstar
    c1 = n * c0 / (1 + xstar^n)
    c1 <= c0 && return Inf
    return acos(-c0 / c1) / sqrt(c1^2 - c0^2)
end

# 数值判据：从平衡点出发积分 t ∈ [0, total·h]，弃前段暂态，
# 尾段振幅（max − min）超过阈值即判为自持振荡
function oscillates(n, τ; h = 0.01, total = 4000, tail = 1500, thresh = 0.05)
    x = euler_delay(mckey_glass, 2.0, (n = n, L = L, Vmax = VMAX), h, total, τ;
        history_value = equilibrium(n))
    tailv = @view x[(total - tail + 1):total]
    return (maximum(tailv) - minimum(tailv)) > thresh
end

function main()
    book_theme!()
    tau_list = collect(0.02:0.01:1.0)
    n_list = collect(1:10)
    matrix = zeros(Int, length(tau_list), length(n_list))

    for (i, τ) in enumerate(tau_list), (j, n) in enumerate(n_list)
        matrix[i, j] = oscillates(n, τ) ? 1 : 0
    end

    # 自检：解析边界应与正文数值 τ_c(2,3,4) ≈ 0.71/0.23/0.14 吻合
    for n in 2:4
        @printf("τ_c(%d) = %.3f\n", n, tau_c(n))
    end
    # 自检：τ = 0.2 一列应从 n = 4 起转为振荡
    col = [matrix[searchsorted(tau_list, 0.2)[1], j] for j in eachindex(n_list)]
    @printf("τ=0.2 列振荡起点 n = %d\n", findfirst(>(0), col))

    fig = Figure(size = (520, 380))
    ax = Axis(fig[1, 1]; xlabel = "τ", ylabel = "n", limits = (0, 1.0, 0.5, 10.5))
    heatmap!(ax, tau_list, n_list, Float64.(matrix);
        colormap = cgrad([:white, :black]))
    curve = [(tau_c(n), n) for n in 2:10 if isfinite(tau_c(n))]
    lines!(ax, [p[1] for p in curve], [p[2] for p in curve];
        color = :crimson, linewidth = 1.8, label = "analytic τ_c (n)")
    lines!(ax, [0.2, 0.2], [0.5, 10.5]; color = :royalblue,
        linewidth = 1.2, linestyle = :dash, label = "τ = 0.2 slice")
    axislegend(ax; position = :rb)

    fig, Dynamics.save(fig, "mckey-stability")
end

main()
