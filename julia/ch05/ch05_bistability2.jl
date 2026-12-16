# 双稳态（二）：dot(r) = r(μ - r² + r⁴ - 0.28r⁶) 的 S 形分岔图与磁滞回线
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bistability2.jl
# 输出：images/bistability2.png
#
# 非零分支按 s = r² 参数化：μ(s) = s - s² + 0.28s³。
# 拐折点 μ'(s)=0 给出 s = 0.714（μ_B ≈ 0.305）与 s = 1.667（μ_A ≈ 0.185）；
# 原点在 μ = 0 经历超临界 Hopf，环的鞍结分岔在 μ_A、μ_B。

using CairoMakie
using Dynamics

function main()
    book_theme!()

    mu_of = s -> s - s^2 + 0.28 * s^3
    s_dn = range(0.004, 0.7143; length=220)   # 下支（稳定，实线）
    s_md = range(0.7143, 1.6667; length=160)  # 中支（不稳定，虚线）
    s_up = range(1.6667, 2.46; length=160)    # 上支（稳定，实线）

    fig = Figure(size=(520, 380))
    ax = Axis(fig[1, 1];
        xlabel=rich("μ"), ylabel="r",
        limits=(-0.15, 0.72, -0.04, 1.65),
        xticks=([0.0, 0.1852, 0.3051], ["0", rich("μ", subscript("A")), rich("μ", subscript("B"))]),
        yticks=[0.0, 0.5, 1.0, 1.5],
    )
    lines!(ax, [-0.15, 0], [0, 0]; color=:black, linewidth=1.4)                # r=0，μ<0 稳定
    lines!(ax, [0, 0.72], [0, 0]; color=:black, linewidth=1.4, linestyle=:dash) # r=0，μ>0 失稳
    lines!(ax, mu_of.(s_dn), sqrt.(s_dn); color=:black, linewidth=1.4)
    lines!(ax, mu_of.(s_md), sqrt.(s_md); color=:black, linewidth=1.4, linestyle=:dash)
    lines!(ax, mu_of.(s_up), sqrt.(s_up); color=:black, linewidth=1.4)
    # 磁滞跳变：μ 增到下支端点 μ_B 向上跳；μ 减到上支端点 μ_A 向下跳
    arrows2d!(ax, [Point2f(0.3051, 0.9), Point2f(0.1852, 1.28)],
        [Point2f(0, 0.45), Point2f(0, -0.62)];
        color=:black, shaftwidth=1.4, tiplength=14, tipwidth=9)

    return fig, Dynamics.save(fig, "bistability2")
end

main()
