# Lorenz 周期窗口的结构判据：截面点数、每周期绕瓣圈数、极大值簇数（正文 08:450）
# 运行（仓库根目录）：julia --project julia/ch08/ch08_lorenz_window.jl
# 输出：stdout（无配图）
#
# 习题问 ρ ≈ 99.96 处"每周期绕三个叶瓣"的那条环。可用判据有两条：
#   1) 截面点数：x 上穿 0 时记录 y，聚簇后数相异点 → Poincaré 映射的周期；
#   2) 绕瓣圈数：z 的局部极大点数 / 周期数 → 分岔图上"周期 3"一说的计数口径。
# 常见的第三条"在时间序列上数几条带"不可靠：x 的极大值在两条周期 2 环上都几乎重合
# （成 1 簇），数不出倍周期结构，故此处不再列。
# 结论：ρ = 100.0 是每周期绕 3 瓣的那条（截面 1 点、T ≈ 1.098）；ρ = 99.96 已把它
# 倍周期一次（截面 2 点、每周期 6 瓣、T ≈ 2.197）。判据固化在 test/baselines/ch08.jl。

using Dynamics
using Printf

const SIGMA = 10.0
const DT = 0.002
const T_END = 3000.0
const DISCARD = 2000.0

function window(rho; beta = 8 / 3, u0 = [0.5, 1.0, 1.0])
    traj, ts = solve_traj(lorenz, u0, (sigma = SIGMA, beta = beta, rho = rho),
        (0.0, T_END), round(Int, T_END / DT) + 1)
    tc, yc = crossings(ts, traj[1, :], traj[2, :], 0.0)
    keep = tc .> DISCARD
    tk, s = tc[keep], yc[keep]
    cl = cluster_means(s)
    nper = length(s) / max(length(cl), 1)
    zm, _ = local_maxima(ts, traj[3, :])
    (n = length(s), p = section_period(s; tol = 1e-3), m = length(cl),
        laps = round(Int, count(t -> t > DISCARD, zm) / nper),
        T = round((tk[end] - tk[1]) / nper; digits = 4), vals = cl)
end

function main()
    println("Lorenz 窗口细扫（σ = 10, β = 8/3, dt = $DT, t_end = $T_END, discard = $DISCARD, 初值 (0.5,1,1)）\n")
    @printf("%8s %8s %6s %6s %8s %8s  %s\n", "ρ", "截面点", "时移 p", "截面簇", "圈/周期", "T", "截面簇值")
    for rho in (99.0, 99.5, 99.8, 99.9, 99.94, 99.96, 99.98, 100.0, 100.2, 100.4, 100.6)
        r = window(rho)
        vals = join((@sprintf("%.4f", c) for c in first(r.vals, min(4, length(r.vals)))), " ")
        if r.p == 0
            @printf("%8.2f %8d %6d %6d %8s %8s  %s …（无重复 → 非周期）\n",
                rho, r.n, r.p, r.m, "—", "—", vals)
        else
            @printf("%8.2f %8d %6d %6d %8d %8.4f  %s\n", rho, r.n, r.p, r.m, r.laps, r.T, vals)
        end
    end

    println("\n习题 08:450 的两条判据对照：")
    for rho in (100.0, 99.96)
        r = window(rho)
        @printf("  ρ = %.2f：截面 %d 点（p = %d），每周期绕瓣 %d 圈，T ≈ %.4f\n",
            rho, r.m, r.p, r.laps, r.T)
    end

    println("\nβ 约定对窗口边界的影响（同一 ρ 网格，圈/周期与簇数）：")
    for beta in (8 / 3, 2.667)
        print("  β = $(round(beta; digits = 4))：")
        for rho in (99.92, 99.94, 99.96, 99.98)
            r = window(rho; beta = beta)
            @printf("ρ=%.2f→%d点/%d圈  ", rho, r.m, r.laps)
        end
        println()
    end

    println("\n多稳共存：ρ = 99.96 处两条周期 2 环，落点取决于初值")
    for u0 in ([0.5, 1.0, 1.0], [1.0, 1.0, 1.0], [1.0, 1.0, 10.0])
        r = window(99.96; u0 = u0)
        @printf("  初值 %-16s → 截面 %d 点，圈/周期 %d，T ≈ %.4f，簇值 %s\n",
            string(u0), r.m, r.laps, r.T, join((@sprintf("%.4f", c) for c in r.vals), " "))
    end
end

main()
