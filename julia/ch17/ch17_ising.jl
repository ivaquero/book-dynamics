# 第 17 章「Ising 模型」一节配图：二维方格 Ising 的磁化强度与比热。
# Metropolis 单旋翻转蒙特卡洛（J=1，k_B=1，周期边界），L=32，每个温度先 2000 拍
# 平衡、再 4000 拍测量；比热由能量涨落 ⟨E²⟩−⟨E⟩² 除以 N T² 给出。
# 与 Onsager 1944 的自发磁化精确式
#   m*(T) = (1 - sinh^(-4)(2/T))^(1/8)   (T < T_c)
# 逐点对比，T_c = 2/ln(1+√2)。临界点附近的偏离是有限尺寸圆化与临界减速所致，
# 正文按脚本打印值引用。
# 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch17/ch17_ising.jl
# 输出：images/ising-critical.png

using CairoMakie
using Dynamics
using Printf
using Random

const SEED = 20261212
const L = 32
const NN = L * L
const BURN = 2000
const SAMPLES = 4000
const TS = [1.5, 1.8, 2.0, 2.1, 2.2, 2.27, 2.35, 2.5, 2.8, 3.2]
const TC = 2 / log(1 + sqrt(2))
const NAME = "ising-critical"

function onsager_m(T::Real)
    T >= TC && return 0.0
    return (1 - sinh(2 / T)^-4)^0.125
end

function main()
    book_theme!()
    rng = MersenneTwister(SEED + 21)
    s = ones(Int8, L, L)

    "翻一个自旋前的 onsite 能量贡献 −s_i·Σ_邻居 s_j"
    function onsite(i::Int, j::Int)
        up, dn = s[mod1(i - 1, L), j], s[mod1(i + 1, L), j]
        lf, rt = s[i, mod1(j - 1, L)], s[i, mod1(j + 1, L)]
        return -Float64(s[i, j]) * (up + dn + lf + rt)
    end

    function sweep!(T::Real, n::Int)
        for _ in 1:n
            for _ in 1:NN
                i, j = rand(rng, 1:L), rand(rng, 1:L)
                dE = -2 * onsite(i, j)
                if dE ≤ 0 || rand(rng) < exp(-dE / T)
                    s[i, j] = -s[i, j]
                end
            end
        end
    end

    function measure(T::Real, n::Int)
        msum, esum, esq = 0.0, 0.0, 0.0
        for _ in 1:n
            sweep!(T, 1)
            mm = abs(sum(s)) / NN
            # onsite 求和对每条键计了两次，故真实 E/N 要再乘 1/2
            ee = 0.5 * sum(onsite(i, j) for i in 1:L, j in 1:L) / NN
            msum += mm; esum += ee; esq += ee * ee
        end
        nf = Float64(n)
        ebar = esum / nf
        ve = esq / nf - ebar^2
        return msum / nf, ebar, NN * ve / T^2      # C_V / N = N·var(E/N)/T²
    end

    ms, es, cvs = Float64[], Float64[], Float64[]
    println("  T      m(MC)     m(Onsager)   E/N      C_V/N")
    for T in TS
        sweep!(T, BURN)
        m, e, cv = measure(T, SAMPLES)
        push!(ms, m); push!(es, e); push!(cvs, cv)
        @printf "  %.2f   %.4f    %.4f       %.4f   %.4f\n" T m onsager_m(T) e cv
    end
    k = argmax(cvs)
    @printf "C_V 峰值位置 T = %.2f（T_c = %.5f，L=%d 有限尺寸圆化）\n" TS[k] TC L
    @printf "低温 T=1.5 处 |m_MC − m_Onsager| = %.4f\n" abs(ms[1] - onsager_m(TS[1]))
    @printf "T=2.27 略高于 T_c，实测 m = %.4f 而非 0：临界减速使 %d 拍内未完成重整化\n" ms[6] SAMPLES

    fig = Figure(size=(760, 300))
    ax1 = Axis(fig[1, 1]; xlabel="T", ylabel=L"m = \langle|\sigma|\rangle",
        title="magnetization vs Onsager exact", limits=(1.4, 3.3, 0, 1.05))
    tt = range(1.4, 3.3; length=200)
    lines!(ax1, tt, onsager_m.(tt); color=:black, linewidth=1.4, label=L"m^*(T)=(1-\sinh^{-4}(2/T))^{1/8}")
    scatter!(ax1, TS, ms; color=:crimson, markersize=6, label="Metropolis, L=32")
    vlines!(ax1, [TC]; color=:gray, linestyle=:dash, linewidth=0.9, label=L"T_c=2/\ln(1+\sqrt{2})")
    axislegend(ax1; position=:rb, fontsize=8.5)

    ax2 = Axis(fig[1, 2]; xlabel="T", ylabel=L"C_V/N", title="specific heat from energy fluctuations",
        limits=(1.4, 3.3, nothing, nothing))
    lines!(ax2, TS, cvs; color=:navy, linewidth=1.3)
    scatter!(ax2, TS, cvs; color=:navy, markersize=6)
    vlines!(ax2, [TC]; color=:gray, linestyle=:dash, linewidth=0.9, label=L"T_c")
    axislegend(ax2; position=:rt, fontsize=8.5)
    ax2.title = "peak C_V/N = $(round(cvs[k]; digits=3)) at T = $(round(TS[k]; digits=2))"

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
