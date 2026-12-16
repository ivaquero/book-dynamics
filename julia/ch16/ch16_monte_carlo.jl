# 第 16 章 Monte Carlo 积分算例
# 估计 ∫₀¹ x² dx，对比梯形法，并扫描 N 验证误差按 O(1/√N) 收敛。
# 随机数由 Julia 的 MersenneTwister(2024) 生成
# 运行（仓库根目录）：julia --project julia/ch16/ch16_monte_carlo.jl
# 输出：images/mc-convergence.png

using Printf
using Random
using Statistics
using CairoMakie
using Dynamics

const SEED = 2024
const N = 10_000
const H = 0.1
const TRUE_VALUE = 1 / 3
const NAME = "mc-convergence"

f(x) = x .^ 2

"""复合梯形公式，返回积分值与区间数。"""
function trapezoid(f, a, b, h)
    x = collect(a:h:(b + h / 2))
    y = f.(x)
    return h * (y[1] / 2 + sum(y[2:end-1]) + y[end] / 2), length(x) - 1
end

"""均匀抽样估计量 `(b-a)·mean(f(x))`。"""
monte_carlo(rng, f, a, b, n) = (b - a) * mean(f.(a .+ (b - a) .* rand(rng, n)))

"""逐样本量给出 Monte Carlo 绝对误差。"""
convergence(rng, f, a, b, ns) = [abs(monte_carlo(rng, f, a, b, n) - TRUE_VALUE) for n in ns]

function main()
    book_theme!()

    rng = MersenneTwister(SEED)
    mc_value = monte_carlo(rng, f, 0.0, 1.0, N)
    trap_value, n_intervals = trapezoid(f, 0.0, 1.0, H)

    @printf("精确值              = %.6f\n", TRUE_VALUE)
    @printf("Monte Carlo (N=%d) = %.6f，误差 %.2e\n", N, mc_value, abs(mc_value - TRUE_VALUE))
    @printf("梯形法 (h=%.1f, %d 段) = %.6f，误差 %.2e\n",
            H, n_intervals, trap_value, abs(trap_value - TRUE_VALUE))
    @printf("理论误差量级 σ/√N  = %.2e\n", sqrt(4 / 45) / sqrt(N))

    ns = round.(Int, exp10.(range(1, 5; length=25)))
    errs = convergence(MersenneTwister(SEED), f, 0.0, 1.0, ns)

    fig = Figure(size=(760, 330))
    ax_mc = Axis(fig[1, 1]; xscale=log10, yscale=log10,
                 xlabel="N", ylabel="absolute error",
                 limits=(10, 1e5, 1e-5, 1))
    scatterlines!(ax_mc, ns, errs; color=:blue, markersize=3, label="Monte Carlo")
    ref = errs[1] .* (ns ./ ns[1]) .^ (-0.5)
    lines!(ax_mc, ns, ref; color=:black, linestyle=:dash, linewidth=0.9,
           label=L"O(N^{-1/2})")
    lines!(ax_mc, ns, fill(abs(trap_value - TRUE_VALUE), length(ns));
           color=:orange, linewidth=1.0, label="trapezoid h=$(H) (fixed)")
    axislegend(ax_mc; position=:rt)

    ax_cmp = Axis(fig[1, 2]; xlabel=L"$x^2$", ylabel="density", limits=(0, 1, nothing, nothing))
    samples = rand(rng, 600)
    hist!(ax_cmp, f.(samples); bins=30, normalization=:pdf, color=(:blue, 0.6))
    vlines!(ax_cmp, [TRUE_VALUE]; color=:black, linewidth=1.2, label=L"$1/3$")
    vlines!(ax_cmp, [mc_value]; color=:red, linestyle=:dash, linewidth=1.2, label="estimate")
    axislegend(ax_cmp; position=:rt)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
end

main()
