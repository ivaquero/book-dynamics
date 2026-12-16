# 时滞 Lotka–Volterra 捕食者妊娠期的分岔级联：τ = 1, 1.2, 1.25, 1.5 的相平面
# 运行（仓库根目录）：julia --project julia/ch12/ch12_lv_delay.jl
# 输出：images/lv-delay.png
#
# 模型（正文第 12 章，r₁ = r₂ = 1, a₁₁ = a₁₂ = 1, a₂₁ = 2, a₂₂ = 1）：
#   ẋ(t) = x(t)·(r₁ - a₁₁·x(t-τ) - a₁₂·y(t-τ))
#   ẏ(t) = y(t)·(-r₂ + a₂₁·x(t-τ) - a₂₂·y(t-τ))
# 正文断言：τ = 1 简单极限环；1.2 周期 2；1.25 周期 4；1.5 混沌。
# 数值方法：定步长 RK4 的步段法，dt = 0.005 使四个 τ 均为 dt 整数倍；
# RK 中间阶段的延迟值在相邻历史网格点上线性插值。

using CairoMakie
using Dynamics

const R1, R2 = 1.0, 1.0
const A11, A12, A21, A22 = 1.0, 1.0, 2.0, 1.0
const DT = 0.005

function f(u, ud)
    x, y = u
    xd, yd = ud
    return [x * (R1 - A11 * xd - A12 * yd),
            y * (-R2 + A21 * xd - A22 * yd)]
end

function orbit(tau; t_end=400.0, discard=150.0)
    k = round(Int, tau / DT)                  # 延迟网格数（τ = k·DT）
    N = round(Int, t_end / DT)
    # 列 j 对应时间 (j - k - 1)·DT；j ≤ k+1 为常数历史段
    U = Matrix{Float64}(undef, 2, N + k + 1)
    U[1, 1:k+1] .= 0.8
    U[2, 1:k+1] .= 0.5
    for n in 0:N-1
        cn = n + k + 1                        # u(n·dt) 所在列
        lag0 = view(U, :, n + 1)              # u((n-k)·dt)
        lag1 = 0.5 .* (U[:, n + 1] .+ U[:, n + 2])   # 半步延迟（插值）
        lag2 = view(U, :, n + 2)              # u((n-k+1)·dt)
        u0 = view(U, :, cn)
        k1 = f(u0, lag0)
        k2 = f(u0 .+ DT / 2 .* k1, lag1)
        k3 = f(u0 .+ DT / 2 .* k2, lag1)
        k4 = f(u0 .+ DT .* k3, lag2)
        U[:, cn + 1] = u0 .+ DT / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    end
    j0 = round(Int, discard / DT) + k + 1
    return @view(U[:, j0:end])
end

function main()
    book_theme!()
    taus = [1.0, 1.2, 1.25, 1.5]
    panels = ["(a)  τ = 1", "(b)  τ = 1.2", "(c)  τ = 1.25", "(d)  τ = 1.5"]
    pos = [(1, 1), (1, 2), (2, 1), (2, 2)]   # a 左上 b 右上 c 左下 d 右下

    fig = Figure(size=(660, 560))
    for (tau, lab, (r, c)) in zip(taus, panels, pos)
        M = orbit(tau)
        colax = axes(M, 2)
        M = M[:, first(colax):8:last(colax)]   # 作图抽稀（积分仍用全分辨率）
        ax = Axis(fig[r, c]; title=lab, titlealign=:left,
            xlabel="x(t)", ylabel="y(t)", limits=(0, 2, 0, 5))
        lines!(ax, M[1, :], M[2, :]; color=:steelblue4, linewidth=0.8)
    end

    return fig, Dynamics.save(fig, "lv-delay")
end

main()
