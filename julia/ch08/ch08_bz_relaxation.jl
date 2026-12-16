# BZ 振荡反应（一）：二维约化 Oregonator 的弛豫振荡极限环
# 运行（仓库根目录）：julia --project julia/ch08/ch08_bz_relaxation.jl
# 输出：images/bz-relaxation.png
#
# 模型（正文第 8 章，ɛ₁ = 0.05, q = 0.01, C = 1）：
#   ɛ₁·dX/dτ = X(1 - X) - (X - q)/(X + q)·C·Z
#   dZ/dτ = X - Z
# 两个临界点：原点（鞍点）与 A ≈ (0.1365, 0.1365)（不稳定），轨线奔向闭轨。
# 左：X-Z 相平面极限环；右：沿环一周的 X(τ)、Z(τ) 时间序列——
# 快跳与慢滑段直接呈现"弛豫"特征。

using CairoMakie
using Dynamics
import DifferentialEquations as DE

const EPS1, Q, C = 0.05, 0.01, 1.0

function rhs!(du, u, p, t)
    x, z = u
    du[1] = (x * (1 - x) - (x - Q) / (x + Q) * C * z) / EPS1
    du[2] = x - z
    return nothing
end

function main()
    book_theme!()
    prob = DE.ODEProblem(rhs!, [0.5, 0.4], (0.0, 40.0), ())
    sol = DE.solve(prob, DE.Tsit5(); reltol=1e-10, abstol=1e-12)
    ts = range(12.0, 40.0; length=4200)       # 密输出一周采样，去掉入轨瞬态
    t = collect(ts)
    xs = [sol(v)[1] for v in ts]
    zs = [sol(v)[2] for v in ts]
    m = trues(length(t))

    fig = Figure(size=(700, 290))
    ax1 = Axis(fig[1, 1]; xlabel="X", ylabel="Z", title="phase plane",
        titlealign=:left, limits=(-0.05, 1.0, -0.04, 0.55))
    lines!(ax1, xs[m], zs[m]; color=:slateblue, linewidth=0.9)
    scatter!(ax1, [0.0, 0.1365], [0.0, 0.1365];
        markersize=7, color=:black, marker=:xcross, strokecolor=:black)
    text!(ax1, [0.05], [0.09]; text=["A"], fontsize=10)

    ax2 = Axis(fig[1, 2]; xlabel="τ", title="X(τ), Z(τ)",
        titlealign=:left, limits=(minimum(t[m]), maximum(t[m]), -0.03, 1.05))
    lines!(ax2, t[m], xs[m]; color=:slateblue, linewidth=1.0, label="X")
    lines!(ax2, t[m], zs[m]; color=:darkorange, linewidth=1.0, label="Z")
    axislegend(ax2; position=(10, 10), framevisible=false)

    return fig, Dynamics.save(fig, "bz-relaxation")
end

main()
