# 第 14 章：时滞反馈抑制 Mackey–Glass 振荡（打印表 14.1）
# 运行（仓库根目录）：julia --project julia/ch14/ch14_pyragas_mackey_glass.jl
# 输出：images/pyragas-mackey-glass.png
# 延迟语义：受控方程中的延迟严格取正文的 τ = 2（旧版逐字复刻 python 索引，
# 有效延迟实为 2τ，已修正）；历史函数覆盖 [−(τ+τ_fb), 0]，使 x(t−τ_fb) 在 t ≥ 0 全程有定义。

using CairoMakie
using Printf
using Dynamics

const L = 6.0
const VMAX = 16.0
const NN = 9
const TAU = 2.0
const TAU_FB = 2.14
const GAINS = (1.0, 2.0, 4.0, 8.0, 16.0)
const T_END = 300.0
const DT = 5e-4
const TAIL = 0.9

"""16·x¹⁰ − 6·x⁹ − 6 = 0 的唯一正实根（正文式 V_max·X^(n+1) − L·X^n − L = 0 在 n = 9 时的定态方程）。"""
function equilibrium()
    f(x) = VMAX * x^(NN + 1) - L * x^NN - L
    lo, hi = 0.0, 2.0
    for _ in 1:200
        mid = (lo + hi) / 2
        f(mid) > 0 ? (hi = mid) : (lo = mid)
    end
    return (lo + hi) / 2
end

# 历史函数：与旧版同形——在 [−τ, 0] 上为 x0 + 0.2·sin 的 4 个完整振荡周期，更早时刻沿用该表达式。
history(t, x0) = x0 + 0.2 * sin(8π * (t + TAU) / TAU)

function integrate(gain, tau_fb; t_end=T_END, dt=DT, x0=1.0)
    lag = round(Int, TAU / dt)
    fl = iszero(tau_fb) ? 0 : round(Int, tau_fb / dt)
    pre = lag + fl                       # 前置历史样本数，覆盖 [−(τ+τ_fb), 0]
    steps = Int(t_end / dt)

    xv = Vector{Float64}(undef, pre + steps + 1)
    for k in 0:pre
        xv[k + 1] = history((k - pre) * dt, x0)
    end
    # 下标映射：xv[pre + i + 1] 存放 x(t_i)，t_i = i·dt；延迟值直接按 −lag / −fl 取。
    for i in 1:steps
        cur = pre + i
        z = xv[cur - lag]^NN
        dx = L - VMAX * z / (1 + z) * xv[cur]
        if !iszero(fl)
            dx += gain * (xv[cur - fl] - xv[cur])
        end
        xv[cur + 1] = xv[cur] + dt * dx
    end
    return collect(0:steps) .* dt, xv[(pre + 1):(pre + steps + 1)]
end

function tail_amplitude(series; frac=TAIL)
    start = firstindex(series) + floor(Int, (lastindex(series) - firstindex(series) + 1) * frac)
    tail = series[start:end]
    return maximum(tail) - minimum(tail)
end

function gain_table()
    free = tail_amplitude(integrate(0.0, 0.0)[2])
    @printf("未受控（K = 0）残余振幅 = %.3f\n", free)
    for gain in GAINS
        amp = tail_amplitude(integrate(gain, TAU_FB)[2])
        @printf("K = %5.2f：残余振幅 = %.3f（降为 %.1f%%）\n", gain, amp, amp / free * 100)
    end
end

function main()
    book_theme!()
    xstar = equilibrium()
    fig = Figure(size=(560, 440))
    ax_free = Axis(fig[1, 1]; xlabel="t", ylabel="X(t)", limits=(100, T_END, 0, 26))
    ax_ctrl = Axis(fig[2, 1]; xlabel="t", ylabel="X(t)", limits=(100, T_END, 0, 26))
    for (ax, gain, label) in ((ax_free, 0.0, "K = 0"), (ax_ctrl, 8.0, "K = 8"))
        t, x = integrate(gain, iszero(gain) ? 0.0 : TAU_FB)
        @printf("受控对照（%s）末段范围：[%.3f, %.3f]\n", label, minimum(x), maximum(x))
        # 60 万点直接入图会让 SVG 膨胀到数 MB；每 100 点抽样足够显示弛豫振荡。
        stride = 100
        lines!(ax, t[1:stride:end], x[1:stride:end]; linewidth=0.9)
        hlines!(ax, xstar; color=:gray, linestyle=:dash, linewidth=0.8)
        text!(ax, 104.0, 23.92; text=label, fontsize=9)
    end
    ax_free.title = "Pyragas on Mackey-Glass (X* ≈ $(round(xstar; digits=3)))"

    path = Dynamics.save(fig, "pyragas-mackey-glass")
    println("X* = $(@sprintf("%.16g", xstar))")
    gain_table()
    return fig, path
end

main()
