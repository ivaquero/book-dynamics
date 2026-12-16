# Duffing 方程（Γ = 0，阻尼 k = 0.3）的相图：双阱、鞍点与分界线
# 运行（仓库根目录）：julia --project julia/ch04/ch04_duffing_phase.jl
# 输出：images/duffing-phase.png
#
# 系统（正文第 4 章例，α = 1, β = -1, k = 0.3, Γ = 0）：
#   ẋ = y,   ẏ = x - x³ - 0.3 y
# 临界点：O = (0,0) 鞍（λ ≈ 0.86 / -1.16），M = (-1,0) 与 N = (1,0) 稳定焦点。
# 鞍点 O 的稳定流形 W^s(O) 即两个吸引盆的分界：数值上从 O ± δ·v_s 沿
# 反向流积分（时间反演后 v_s 成为不稳定方向），得到贯穿双阱的分界线。

using CairoMakie
using Dynamics
using LinearAlgebra

const K = 0.3
f(u) = [u[2], u[1] - u[1]^3 - K * u[2]]

function step(u, h)
    k1 = f(u); k2 = f(u .+ h/2 .* k1); k3 = f(u .+ h/2 .* k2); k4 = f(u .+ h .* k3)
    return u .+ h/6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

function flow(u0, h, n)
    pts = [copy(u0)]
    u = Float64.(u0)
    for _ in 1:n
        u = step(u, h)
        (abs(u[1]) > 6 || abs(u[2]) > 6) && break
        push!(pts, copy(u))
    end
    return pts
end

function main()
    book_theme!()
    # 鞍点 O 的稳定特征向量（λ_s = (-0.3 - √4.09)/2 ≈ -1.161）
    ls = (-K - sqrt(K^2 + 4)) / 2
    vs = [1.0, ls] / norm([1.0, ls])
    δ = 1e-3

    # 分界线两端：O ± δ·v_s 沿反向流（h < 0）延伸
    sep_p = flow(δ .* vs, -0.002, 6000)
    sep_m = flow(-δ .* vs, -0.002, 6000)
    # 两个吸引盆内的典型轨线（取各阱环内点，避免远场绕环）
    tr_r = flow([1.25, 0.45], 0.002, 30000)
    tr_l = flow([-1.25, 0.45], 0.002, 30000)

    fig = Figure(size=(680, 460))
    ax = Axis(fig[1, 1]; xlabel="x", ylabel="y",
        limits=(-2.1, 2.1, -1.9, 1.9), aspect=1.0)
    toxy(pts) = (first.(pts), last.(pts))
    for pts in [sep_p, sep_m]
        x, y = toxy(pts)
        lines!(ax, x, y; color=:dimgray, linewidth=1.5)
    end
    for pts in [tr_r, tr_l]
        x, y = toxy(pts)
        lines!(ax, x, y; color=:steelblue4, linewidth=0.9)
    end
    scatter!(ax, [-1.0, 1.0], [0.0, 0.0]; markersize=6, color=:crimson)  # M, N
    scatter!(ax, [0.0], [0.0]; marker=:xcross, markersize=9, color=:black) # O
    text!(ax, Point2f(1.09, 0.03); text="N", fontsize=11, align=(:left, :bottom), color=:black)
    text!(ax, Point2f(-1.09, 0.03); text="M", fontsize=11, align=(:right, :bottom), color=:black)
    text!(ax, Point2f(0.09, 0.07); text="O", fontsize=11, align=(:left, :bottom), color=:black)

    return fig, Dynamics.save(fig, "duffing-phase")
end

main()
