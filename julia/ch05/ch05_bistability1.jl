# 双稳态（一）：亚临界 Hopf 规范形 dot(r) = r(μ + r² - r⁴) 的分岔图
# 运行（仓库根目录）：julia --project julia/ch05/ch05_bistability1.jl
# 输出：images/bistability1.png
#
# 非零分支即 μ = r⁴ - r²（s = r² 的两支），鞍结点在 μ_S = -1/4（r ≈ 0.71）；
# 实线为稳定支，虚线为不稳定支；竖直箭头为 μ 往复扫掠时的跳变（磁滞）。

using CairoMakie
using Dynamics

function main()
    book_theme!()

    s_lo = range(0.004, 0.5; length=200)    # 不稳定内环（中间虚支）
    s_hi = range(0.5, 1.28; length=200)     # 稳定外环（上实支）
    mu_lo = s_lo .^ 2 .- s_lo;  r_lo = sqrt.(s_lo)
    mu_hi = s_hi .^ 2 .- s_hi;  r_hi = sqrt.(s_hi)

    fig = Figure(size=(520, 380))
    ax = Axis(fig[1, 1];
        xlabel=rich("μ"), ylabel="r",
        limits=(-0.45, 0.45, -0.04, 1.22),
        xticks=([-0.25, 0.0], [rich("μ", subscript("s")), "0"]),
        yticks=[0.0, 0.5, 1.0],
    )
    lines!(ax, [-0.45, 0], [0, 0]; color=:black, linewidth=1.4)               # r=0，μ<0 稳定
    lines!(ax, [0, 0.45], [0, 0]; color=:black, linewidth=1.4, linestyle=:dash) # r=0，μ>0 失稳
    lines!(ax, mu_lo, r_lo; color=:black, linewidth=1.4, linestyle=:dash)     # 不稳定环
    lines!(ax, mu_hi, r_hi; color=:black, linewidth=1.4)                      # 稳定 LALC
    # 磁滞跳变：μ 增过 0 向上跳；μ 减到 μ_S 向下跳
    arrows2d!(ax, [Point2f(0.03, 0.05), Point2f(-0.25, 0.66)],
        [Point2f(0, 0.9), Point2f(0, -0.58)];
        color=:black, shaftwidth=1.4, tiplength=14, tipwidth=9)

    return fig, Dynamics.save(fig, "bistability1")
end

main()
