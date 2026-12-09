# 第 14 章：时滞反馈抑制 Mackey–Glass 振荡（打印表 14.1）
# 运行（仓库根目录）：julia --project julia/ch14_pyragas_mackey_glass.jl
# 输出：images/pyragas-mackey-glass.svg
# 索引逐字复刻 python 侧：buffer[i-1-lag] 在 i<=lag 时取到尾部零区，等效延迟 2τ。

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

"""16·x¹⁰ − 6·x − 6 = 0 的唯一正实根（与 python np.roots 的系数排列一致）。"""
function equilibrium()
    f(x) = VMAX * x^(NN + 1) - L * x - L
    lo, hi = 0.0, 2.0
    for _ in 1:200
        mid = (lo + hi) / 2
        f(mid) > 0 ? (hi = mid) : (lo = mid)
    end
    return (lo + hi) / 2
end

function integrate(gain, tau_fb; t_end=T_END, dt=DT, x0=1.0)
    lag = round(Int, TAU / dt)
    feedback_lag = iszero(tau_fb) ? 0 : round(Int, tau_fb / dt)
    steps = Int(t_end / dt)

    buffer = zeros(steps + lag + 2)
    history = x0 .+ 0.2 .* sin.(collect(range(0.0, 8π; length=lag + 1)))
    buffer[1:(lag + 1)] = history

    x = x0
    series = Vector{Float64}(undef, steps + 1)
    series[1] = x
    for i in 1:steps
        idx = i - 1 - lag
        delayed = idx >= 0 ? buffer[idx + 1] : 0.0
        z = delayed^NN
        dx = L - VMAX * z / (1 + z) * x
        if !iszero(tau_fb)
            fidx = i - 1 - feedback_lag
            fb = fidx >= 0 ? buffer[fidx + 1] : 0.0
            dx += gain * (fb - x)
        end
        x = x + dt * dx
        buffer[lag + i + 1] = x
        series[i + 1] = x
    end
    return (0:steps) .* dt, series
end

function tail_amplitude(series; frac=TAIL)
    tail = series[(floor(Int, length(series) * frac) + 1):end]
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
        # 60 万点直接入图会让 SVG 膨胀到数 MB；每 100 点抽样足够显示弛豫振荡。
        stride = 100
        lines!(ax, t[1:stride:end], x[1:stride:end]; linewidth=0.9)
        hlines!(ax, xstar; color=:gray, linestyle=:dash, linewidth=0.8)
        text!(ax, 104.0, 23.92; text=label, fontsize=9)
    end
    ax_free.title = "Pyragas on Mackey-Glass (X* ≈ $(round(xstar; digits=3)))"

    path = Dynamics.save(fig, "pyragas-mackey-glass")
    gain_table()
    return fig, path
end

main()
