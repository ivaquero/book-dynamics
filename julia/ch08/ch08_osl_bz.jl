# Belousov–Zhabotinsky：二维约化 Oregonator 的 X–Z 相平面（方向场 + 极限环）
# 黑白线稿、全框外 tick、次刻度、
# 均匀短箭头方向场、粗黑闭轨（D 形：左缘快跳近竖直、上下支慢漂近水平）。
# 系统：dX/dτ = (X(1−X) − Z(X−q)/(X+q))/ɛ₁，dZ/dτ = X − Z，ɛ₁=0.05, q=0.01。
# 闭轨范围数值校验：X ∈ [0.011, 0.778]，Z ∈ [0.048, 0.332]，与原图逐项吻合。
# 运行（仓库根目录）：julia --project julia/ch08/ch08_osl_bz.jl
# 输出：images/reaction-bz.png

using CairoMakie
using Dynamics

const EPS1 = 0.05
const QQ = 0.01
const DT = 0.002

function bz2(u)
    X, Z = u
    [((X * (1 - X) - Z * (X - QQ) / (X + QQ)) / EPS1), (X - Z)]
end

function rk4(u0, steps)
    pts = [collect(float.(u0))]
    u = collect(float.(u0))
    for _ in 1:steps
        k1 = bz2(u)
        k2 = bz2(u .+ DT / 2 * k1)
        k3 = bz2(u .+ DT / 2 * k2)
        k4 = bz2(u .+ DT * k3)
        u = u .+ DT / 6 * (k1 .+ 2k2 .+ 2k3 .+ k4)
        push!(pts, u)
    end
    return pts
end

function main()
    fig = Figure(size=(480, 620))
    ax = Axis(fig[1, 1];
        limits=(0, 1.06, 0, 0.56),
        xlabel="X", ylabel="Z",
        xticks=0:0.2:1, yticks=0.1:0.1:0.5,
        xminorticks=5, yminorticks=5,
        xticksize=6, yticksize=6,
        xtickalign=-1, ytickalign=-1,
        xminorticksize=3.5, yminorticksize=3.5,
        xminortickalign=-1, yminortickalign=-1,
        xticklabelsize=16, yticklabelsize=16,
        xlabelsize=19, ylabelsize=19,
        spinewidth=1.0)

    # 方向场：归一短箭头网格
    gx = range(0.03, 1.05; length=17)
    gz = range(0.015, 0.55; length=19)
    dirs = [
        let (a, b) = bz2((x, z))
            n = max(hypot(a, b), 1e-9)
            Point2f(0.021a / n, 0.021b / n)
        end for x in gx, z in gz
    ]
    arrows!(ax, [Point2f(x, z) for x in gx, z in gz], dirs;
        color=:black, linecolor=:black, linewidth=1.0, arrowsize=4.5)

    # 极限环：先跑 45 时间单位瞬态收敛，再记录尾段整周闭轨
    pts = rk4((0.7, 0.2), 30000)
    tail = pts[22500:end]
    Xs = [p[1] for p in tail]
    Zs = [p[2] for p in tail]
    lines!(ax, Xs, Zs; color=:black, linewidth=2.6)

    out = Dynamics.save(fig, "reaction-bz")
    @show minimum(Xs) maximum(Xs)
    @show minimum(Zs) maximum(Zs)
    println("图已保存：", out)
end

main()
