# Lorenz 吸引子上的盒维数 D0、信息维数 D1、关联维数 D2
# 运行（仓库根目录）：julia --project julia/ch08/ch08_attractor_dimensions.jl
# 输出：images/lorenz-dimensions.png

using CairoMakie
using Printf
using Dynamics

const NAME = "lorenz-dimensions"
const FIGSIZE = (760, 620)
const NTOTAL = 2_000_000 # 积分输出点数
const BURN = 200_000     # 丢弃的瞬态
const NS = [4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64]  # 网格档
const STRIDE_BOX = 4     # 网格计数用密集点，缓解有限样本压低
const STRIDE_CORR = 120  # 两两距离用重度抽稀（Theiler 窗），去掉时间关联
const NPTS_CORR = 15_000
const NR = 64            # 关联积分半径档数
const BLOCK = 48         # 分块行宽
const FITLO = 6e-3       # 关联积分拟合窗口（平台区）
const FITHI = 6e-2

# ---- 积分 Lorenz，丢弃瞬态，归一化到单位立方体 ----
function lorenz_raw()
    p = (sigma=10.0, beta=2.667, rho=28.0)
    traj, = solve_traj(lorenz, [0.0, 1.0, 1.05], p, (0.0, 2000.0), NTOTAL)
    X = traj[:, BURN+1:end]
    lo = vec(minimum(X, dims=2))
    hi = vec(maximum(X, dims=2))
    return (X .- lo) ./ (hi .- lo), lo, hi
end

# ---- 第 n 档网格中被占格子的计数 ----
function box_counts(X::AbstractMatrix, n::Int)
    k = fill(0, n * n * n)
    @inbounds for j in axes(X, 2)
        i1 = min(n, max(1, ceil(Int, n * X[1, j])))
        i2 = min(n, max(1, ceil(Int, n * X[2, j])))
        i3 = min(n, max(1, ceil(Int, n * X[3, j])))
        k[(i1 - 1) * n * n + (i2 - 1) * n + i3] += 1
    end
    return filter(>(0), k)
end

function box_series(X::AbstractMatrix, ns)
    M = size(X, 2)
    N0 = Int[]
    S = Float64[]
    for n in ns
        c = box_counts(X, n)
        push!(N0, length(c))
        q = c ./ M
        push!(S, -sum(q .* log.(q)))
    end
    return N0, S
end

# ---- 关联积分：分块累加直方图，不构造 N^2 距离矩阵 ----
function correlation_integral(X::AbstractMatrix)
    M = size(X, 2)
    ax2 = axes(X, 2)
    edges = exp10.(range(log10(5e-5), log10(sqrt(3.0)); length=NR))
    counts = fill(0.0, NR - 1)
    @inbounds for i0 in first(ax2):BLOCK:last(ax2)
        rows = X[:, i0:min(i0 + BLOCK - 1, last(ax2))]
        for j0 in first(ax2):4096:last(ax2)
            cols = X[:, j0:min(j0 + 4096, last(ax2))]
            for a in axes(rows, 2)
                a1 = rows[1, a]; a2 = rows[2, a]; a3 = rows[3, a]
                for d in axes(cols, 2)
                    dx = a1 - cols[1, d]; dy = a2 - cols[2, d]; dz = a3 - cols[3, d]
                    r = sqrt(dx * dx + dy * dy + dz * dz)
                    r >= edges[1] || continue
                    k = searchsortedlast(edges, r)
                    1 <= k < NR && (counts[k] += 1)
                end
            end
        end
    end
    # 有序对全体计入（含 i = j），故 sum(counts) = M^2，C(rmax) = 1
    C = cumsum(counts) ./ float(M * M)
    return view(edges, 2:NR), C
end

# ---- 最小二乘直线拟合 ----
function fit_slope(x, y, m)
    xs = x[m]; ys = y[m]
    k = length(xs)
    mx = sum(xs) / k; my = sum(ys) / k
    den = sum((xs .- mx) .^ 2)
    b = sum((xs .- mx) .* (ys .- my)) / den
    resid = ys .- (my .+ b .* (xs .- mx))
    ssr = sum(resid .^ 2)
    return b, sqrt(ssr / (k - 2) / den), 1 - ssr / sum((ys .- my) .^ 2), my - b * mx
end

function main()
    book_theme!()
    Xall, lo, hi = lorenz_raw()
    Xbox = Xall[:, 1:STRIDE_BOX:end]
    Xcorr = Xall[:, 1:STRIDE_CORR:end]
    ax2 = axes(Xcorr, 2)
    Xcorr = Xcorr[:, first(ax2):min(NPTS_CORR, last(ax2))]
    println("网格计数点数 = $(size(Xbox, 2))   两两距离点数 = $(size(Xcorr, 2))")
    println("原始范围 x[$(round(lo[1]; digits=2)), $(round(hi[1]; digits=2))]  " *
            "y[$(round(lo[2]; digits=2)), $(round(hi[2]; digits=2))]  " *
            "z[$(round(lo[3]; digits=2)), $(round(hi[3]; digits=2))]")

    N0, S = box_series(Xbox, NS)
    s10 = S ./ log(10.0)
    lx = log10.(NS)                                   # x = log10(1/ell)
    m0 = [2 <= i <= 10 for i in eachindex(NS)]
    d0, e0, rr0, a0 = fit_slope(lx, log10.(N0), m0)
    d1, e1, rr1, a1 = fit_slope(lx, s10, m0)

    println("\n== 网格计数（点数 $(size(Xbox, 2))）==")
    println("   n       ell        N(ell)     S/ln10")
    for (n, k, s) in zip(NS, N0, s10)
        @printf " %3d  %9.5f  %9d  %9.5f\n" n inv(n) k s
    end
    lofit = NS[first(findall(m0))]; hifit = NS[last(findall(m0))]
    @printf "\nD0 = %.4f +- %.4f   R2 = %.5f   （拟合 n = %d..%d）\n" d0 e0 rr0 lofit hifit
    @printf "D1 = %.4f +- %.4f   R2 = %.5f\n" d1 e1 rr1

    rmid, C = correlation_integral(Xcorr)
    lr = log10.(rmid); lC = log10.(C)
    println("\nC(rmax) = $(round(last(C); digits=4))  （应趋于 1）")
    valid = findall(x -> isfinite(x) && x > -25.0, lC)
    i0, i1 = first(valid), last(valid)
    m2 = [rmid[i] >= FITLO && rmid[i] <= FITHI for i in eachindex(rmid)]
    d2, e2, rr2, a2 = fit_slope(lr, lC, m2)
    println("\n== 关联积分 C(r)，点数 $(size(Xcorr, 2)) ==")
    println("     r          C(r)        局部斜率")
    for i in i0:2:i1
        sl = (i > i0) ? (lC[i] - lC[i-1]) / (lr[i] - lr[i-1]) : NaN
        @printf " %9.6f  %11.4e  %9s\n" rmid[i] C[i] (isnan(sl) ? "-" : string(round(sl; digits=3)))
    end
    @printf "\nD2 = %.4f +- %.4f   R2 = %.5f   （%d 档，r in [%.4g, %.4g]）\n" d2 e2 rr2 sum(m2) rmid[first(findall(m2))] rmid[last(findall(m2))]
    println("\n== D2 对拟合窗口的敏感性 ==")
    println("  窗口 r            档数   D2       R2")
    for (wl, wh) in [(2e-4, 2e-2), (6e-3, 6e-2), (1.5e-2, 1.5e-1), (3e-2, 4e-1)]
        mm = [rmid[i] >= wl && rmid[i] <= wh for i in eachindex(rmid)]
        count(mm) < 4 && continue
        b2, s2, r22, _ = fit_slope(lr, lC, mm)
        @printf "  [%7.4g, %7.4g]  %4d   %.4f   %.5f\n" wl wh count(mm) b2 r22
    end
    println("Kaplan-Yorke 参考值 D_KY = 2.062")
    println("排序核对 D2 <= D1 <= D0 : ", (d2 <= d1 + 1e-9 && d1 <= d0 + 1e-9) ? "成立" : "违反")

    slope = fill(NaN, length(lr))
    for i in i0+1:i1
        slope[i] = (lC[i] - lC[i-1]) / (lr[i] - lr[i-1])
    end
    ylo = -0.4
    yhi = 3.2
    xfit = LinRange(lr[m2][1], lr[m2][end], 60)

    fig = Figure(size=FIGSIZE)

    ax1 = Axis(fig[1, 1]; title="Lorenz attractor (unit box)", xlabel="x", ylabel="z", aspect=1.15)
    scatter!(ax1, Xall[1, 1:200:end], Xall[3, 1:200:end]; markersize=0.9, color=:gray45, strokewidth=0)
    ylims!(ax1, -0.02, 1.04); xlims!(ax1, -0.02, 1.04)

    ax2 = Axis(fig[1, 2]; title="correlation integral", xlabel=L"\log_{10} r", ylabel=L"\log_{10} C(r)")
    lines!(ax2, lr[i0:i1], lC[i0:i1]; color=:black, linewidth=1.4, label=L"C(r)")
    lines!(ax2, xfit, a2 .+ d2 .* xfit; color=:red, linewidth=1.3, label=string("D2 = ", round(d2; digits=3)))
    axislegend(ax2; position=:rb, margin=(6, 6, 6, 6))

    ax3 = Axis(fig[2, 1]; title="box counting vs entropy", xlabel=L"\log_{10}(1/\ell)",
               ylabel=L"\log_{10} N, \; S/\ln 10")
    lines!(ax3, lx, log10.(N0); color=:black, linewidth=1.2, label=L"\log N(\ell)")
    scatter!(ax3, lx, log10.(N0); markersize=5, color=:black, strokewidth=0)
    lines!(ax3, lx, s10; color=:blue, linewidth=1.2, label=L"S(\ell)/\ln 10")
    scatter!(ax3, lx, s10; markersize=5, color=:blue, marker=:utriangle, strokewidth=0)
    xf0 = LinRange(lx[m0][1], lx[m0][end], 40)
    lines!(ax3, xf0, a0 .+ d0 .* xf0; color=:black, linewidth=1.0, linestyle=:dash, label=string("D0 = ", round(d0; digits=3)))
    lines!(ax3, xf0, a1 .+ d1 .* xf0; color=:blue, linewidth=1.0, linestyle=:dash, label=string("D1 = ", round(d1; digits=3)))
    axislegend(ax3; position=:lt, margin=(6, 6, 6, 6))

    ax4 = Axis(fig[2, 2]; title="running slope of C(r)", xlabel=L"\log_{10} r", ylabel=L"D_2^{\mathrm{eff}}(r)")
    lines!(ax4, lr, slope; color=:green, linewidth=1.4, label="local slope")
    lines!(ax4, [log10(FITLO), log10(FITHI)], [d2, d2]; color=:red, linewidth=1.4, linestyle=:dash, label=string(round(d2; digits=3)))
    lines!(ax4, [log10(FITLO), log10(FITLO)], [ylo, yhi]; color=:gray50, linewidth=0.9, linestyle=:dot, label="window")
    lines!(ax4, [log10(FITHI), log10(FITHI)], [ylo, yhi]; color=:gray50, linewidth=0.9, linestyle=:dot)
    ylims!(ax4, ylo, yhi)
    axislegend(ax4; position=:cb, margin=(6, 6, 6, 6))

    Dynamics.save(fig, NAME)
    println("\n已写出 images/$NAME.png")
    return d0, d1, d2
end

main()
