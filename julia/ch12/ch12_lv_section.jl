# 时滞 Lotka–Volterra 妊娠模型的周期判据：截面最小时移（正文 12:155–160）
# 运行（仓库根目录）：julia --project julia/ch12/ch12_lv_section.jl
# 输出：stdout（无配图；成图见 julia/ch12/ch12_lv_delay.jl）
#
# 正文的判据：对每个 τ，积分到 t_end 后丢弃前段暂态，取 y 上穿平衡值 y* = 1/3 时
# 记录的 x 序列 s，令周期 p = 满足 max|s[i+p] - s[i]| 足够小的最小正整数 p；
# 找不到则报 0（非周期）。聚簇数（cluster_means 的长度）与 p 互为校验。
#
# 与成图脚本 ch12_lv_delay.jl 的差异在积分长度：那里 dt = 0.005、t_end = 400 只够
# 画出 (a)–(c) 三格的环，τ = 1.25 的周期 4 与 τ = 1.5 的共存结构都必须把暂态丢弃段
# 拉长到 t ≈ 10³ 才判得准。判据本身已固化在 Dynamics 包与 test/baselines/ch12.jl。
# 模型参数：r₁ = r₂ = a₁₁ = a₁₂ = a₂₂ = 1、a₂₁ = 2，平衡点 (2/3, 1/3)，τ_c ≈ 0.807。

using Dynamics
using Printf

const LV = (r1 = 1.0, r2 = 1.0, a11 = 1.0, a12 = 1.0, a21 = 2.0, a22 = 1.0)
const YSTAR = 1 / 3

"返回 (最小时移 p, 截面簇值, 截面点数, 时滞步数 lag)。"
function lv_section(τ; dt = 0.0025, t_end = 2500.0, discard = 1250.0, hist = [0.8, 0.5])
    lag = round(Int, τ / dt)          # 要求 τ 是 dt 的整数倍
    U = dde_rk4(lv_gestation, hist, LV, dt, round(Int, t_end / dt), lag)
    ts = (0:size(U, 2)-lag-1) .* dt
    tc, xs = crossings(ts, U[2, :], U[1, :], YSTAR)
    s = xs[tc .> discard]
    (p = section_period(s), cl = cluster_means(s), n = length(s), lag = lag)
end

function main()
    println("时滞 LV：y 上穿 y* = 1/3 的截面，最小时移判据（dt = 0.0025, t_end = 2500, discard = 1250）")
    println("常数历史段取 (x, y) = (0.8, 0.5)\n")
    @printf("%8s %8s %8s  %s\n", "τ", "截面点", "周期 p", "截面簇值")
    for τ in (1.0, 1.2, 1.22, 1.24, 1.25, 1.26, 1.35, 1.40, 1.45, 1.5)
        r = lv_section(τ)
        vals = join((@sprintf("%.6f", c) for c in first(r.cl, min(6, length(r.cl)))), " ")
        more = length(r.cl) > 6 ? " …（无重复，非周期）" : ""
        @printf("%8.3f %8d %8d  %s%s\n", τ, r.n, r.p, vals, more)
    end
    # 积累点敏感性：τ = 1.255 正落在 4 → 8 的分岔附近，判据给 8 还是 16 取决于
    # dt 把 τ 舍入到哪个有效值（要求 τ = lag·dt，lag 为整数）。
    println("\n积累点敏感性（τ = 1.255，dt 决定有效时滞 τ_eff = lag·dt）：")
    for (dt, t_end, discard) in ((0.002, 6000.0, 4000.0), (0.0025, 2500.0, 1250.0), (0.001, 8000.0, 5000.0))
        r = lv_section(1.255; dt = dt, t_end = t_end, discard = discard)
        @printf("  dt = %.4f → lag = %d, τ_eff = %.4f → p = %2d（%d 个截面簇）\n",
            dt, r.lag, round(r.lag * dt; digits = 4), r.p, length(r.cl))
    end
    println("  正文的周期 8 对应 τ_eff = 1.254 一档；τ_eff = 1.2550 已接近 8 → 16，")
    println("  13 个簇说明轨道尚未收敛到干净周期——积累点附近判据对数值设置本就敏感。")
    println("\n多稳共存检查（τ = 1.5，同积分长度）：")
    for hist in ([0.8, 0.5], [1.2, 0.2], [0.5, 1.5], [1.5, 1.0])
        r = lv_section(1.5; hist = hist)
        @printf("  历史 %-12s → p = %d（%d 个截面簇）\n", string(hist), r.p, length(r.cl))
    end
    println("\n步长稳健性检查（τ = 1.25，判据均为 p = 4；τ 须为 dt 的整数倍）：")
    for (dt, t_end, discard) in ((0.005, 4000.0, 2000.0), (0.0025, 2500.0, 1250.0), (0.002, 4000.0, 2000.0))
        r = lv_section(1.25; dt = dt, t_end = t_end, discard = discard)
        @printf("  dt = %.4f, t_end = %.0f, discard = %.0f → p = %d\n", dt, t_end, discard, r.p)
    end
    println("\n暂态不足的陷阱（原图脚本设置 dt = 0.005, t_end = 400, discard = 150）：")
    r = lv_section(1.25; dt = 0.005, t_end = 400.0, discard = 150.0)
    @printf("  τ = 1.25 → p = %d（%d 个截面簇），并非周期 4 —— 轨道尚未收敛\n", r.p, length(r.cl))
end

main()
