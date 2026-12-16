# 案例系统 r(θ)=r0/(1+r0·θ) 的庞加莱截面验证图：
# (a) 相平面螺旋轨线 + 截面射线 Σ + 返回点；(b) 返回映射 P(r)=r/(1+2πr) 的蛛网下降
# 运行（仓库根目录）：julia --project julia/ch04/ch04_poincare_sec2.jl
# 输出：images/poincare-sec2.png

using CairoMakie
using Dynamics

const TWOPI = 2 * pi

# 解析返回映射（正文公式 P(r)=r/(1+2πr)，不做数值积分）
pmap(r) = r / (1 + TWOPI * r)
returns(r0, k) = reduce((x, _) -> pmap(x), 1:k; init = r0)

function main()
    book_theme!()
    r0 = 1.0
    fig = Figure(size = (760, 340))

    # ── (a) 相平面：从 Σ 出发的螺旋 ──────────────────────────
    axa = Axis(fig[1, 1]; limits = ((-1.15, 1.2), (-1.1, 1.1)), aspect = DataAspect(),
               xticklabelsize = 15, yticklabelsize = 15)

    # 两条起点不同的轨线（θ 即时间，一圈 2π，解析解 r(θ)=r0/(1+r0 θ)）
    for rv in (1.0, 0.55)
        th = range(0, 4 * TWOPI, 1400)
        rr = rv ./ (1 .+ rv .* th)
        lines!(axa, rr .* cos.(th), rr .* sin.(th); color = :black, linewidth = 1.3)
    end

    # 截面射线 Σ：正 x 轴 0 < x ≤ 1
    lines!(axa, [0.0, 1.0], [0.0, 0.0]; color = :black, linewidth = 1.8)

    # r0=1 出发的历次返回点（红）
    pts = [returns(r0, k) for k in 0:6]
    scatter!(axa, pts, zeros(length(pts));
            color = :crimson, markersize = 5, marker = :circle,
            strokecolor = :white, strokewidth = 0.6)

    text!(axa, Point2f(0.0, -0.06); text = "0", align = (:right, :top), fontsize = 16)
    text!(axa, Point2f(r0, -0.06); text = rich("r", subscript("0")),
          align = (:center, :top), fontsize = 16)
    text!(axa, Point2f(pts[2], 0.05); text = rich("r", subscript("1")),
          align = (:center, :bottom), fontsize = 16)
    text!(axa, Point2f(1.05, 0.02); text = rich("Σ"), align = (:left, :bottom), fontsize = 17)

    axa.xlabelvisible = false
    axa.ylabelvisible = false
    axa.xticklabelsvisible = false
    axa.yticklabelsvisible = false
    axa.xticksvisible = false
    axa.yticksvisible = false

    # ── (b) 返回映射 P 的蛛网：代数收敛 1/n ──────────────────
    axb = Axis(fig[1, 2]; xlabel = "r", ylabel = "P(r)",
               limits = ((0, 1), (0, 1)), aspect = DataAspect(),
               xticklabelsize = 15, yticklabelsize = 15)
    rg = range(0, 1, 200)
    lines!(axb, rg, rg; color = :gray40, linewidth = 1.0)          # y = x 对角线
    lines!(axb, rg, pmap.(rg); color = :black, linewidth = 1.4)    # P 曲线

    # 蛛网：从 (r0,r0) 竖直到 P 曲线、水平回对角线，循环 8 次
    x, y = r0, r0
    webx = Float64[x]
    weby = Float64[y]
    for _ in 1:8
        y = pmap(x)
        push!(webx, x); push!(weby, y)     # 竖直段终点（P 曲线上）
        push!(webx, y); push!(weby, y)     # 水平段终点（对角线上）
        x = y
    end
    lines!(axb, webx, weby; color = :crimson, linewidth = 1.0)
    scatter!(axb, webx[1:2:end], weby[1:2:end]; color = :crimson, markersize = 4)

    return fig, Dynamics.save(fig, "poincare-sec2")
end

main()
