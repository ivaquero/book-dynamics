# 第 18 章「鸟群 Boids」配图（基于 Agents.jl v7，不手写主循环）。
# 框架负责：ContinuousSpace（周期边界、按间距分格的邻居索引）、nearby_agents 的邻居查询、
# move_agent!(agent, model, dt) 的位置推进（内含 update_vel! 钩子）、run!(; mdata) 的逐步序参量、
# abmplot! 的主体绘制。脚本只写 Reynolds 三力本身，以及周期边界下的最短映像位移。
# 三个模型问题：三力各向的贡献（关掉某条力看秩序是否还成立）、极化度随时间的增长、
# 以及把转向噪声当控制参量时出现的有序—无序突变（与第 17 章的临界现象对照）。
# 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch18/ch18_boids.jl
# 输出：images/abm-boids.png

using Agents
using CairoMakie
using Dynamics
using Random
using Printf
using Statistics

const SEED = 20261212
const BOX = (100.0, 100.0)
const NB = 120                   # 主体（鸟）数
const STEPS = 300
const DT = 0.5                   # 推进步长：move_agent! 按 vel·dt 前进
const WC, WA, WS = 0.9, 1.2, 1.6 # 凝聚 / 对齐 / 分离三力的权重
const RR, RSEP = 12.0, 4.0       # 感知半径与分离半径
const NAME = "abm-boids"
const FIGSIZE = (760, 430)

@agent struct Bird(ContinuousAgent{2, Float64})
end

"周期边界（环面）下的最短映像位移"
function wrapped(d, model)
    ss = spacesize(model)
    return SVector(d[1] - ss[1] * round(d[1] / ss[1]), d[2] - ss[2] * round(d[2] / ss[2]))
end

"Reynolds 三力：凝聚（指向邻域质心）、对齐（趋向邻域平均速度）、分离（避开过近者）"
function boid_step!(a, model)
    R, rsep = model.R, model.rsep
    cx = cy = ax_ = ay_ = sx = sy = 0.0
    nb = 0
    nsep = 0
    for b in nearby_agents(a, model, R)
        d = wrapped(b.pos .- a.pos, model)
        dd = sqrt(d[1]^2 + d[2]^2)
        dd > R && continue       # 邻居索引是近似搜索，这里做精确剔除
        nb += 1
        cx += d[1]
        cy += d[2]
        ax_ += b.vel[1]
        ay_ += b.vel[2]
        if dd < rsep && dd > 1e-9
            sx -= d[1] / (dd * dd)
            sy -= d[2] / (dd * dd)
            nsep += 1
        end
    end
    fx = fy = 0.0
    if nb > 0
        fx += model.wc * cx / nb + model.wa * (ax_ / nb - a.vel[1])
        fy += model.wc * cy / nb + model.wa * (ay_ / nb - a.vel[2])
    end
    fx += model.ws * sx
    fy += model.ws * sy
    vx = a.vel[1] + DT * fx
    vy = a.vel[2] + DT * fy
    if model.noise > 0
        ang = (2rand(abmrng(model)) - 1) * model.noise
        co, si = cos(ang), sin(ang)
        vx, vy = co * vx - si * vy, si * vx + co * vy
    end
    v = sqrt(vx^2 + vy^2)
    if v > model.vmax
        vx, vy = vx * model.vmax / v, vy * model.vmax / v
    elseif v < model.vmin && v > 0
        vx, vy = vx * model.vmin / v, vy * model.vmin / v
    end
    a.vel = SVector(vx, vy)
    move_agent!(a, model, DT)
    return
end

"极化度：群体平均速度方向的一致性，P = |Σv| / Σ|v| ∈ [0,1]"
function polarization(model)
    sx = sy = 0.0
    tot = 0.0
    for a in allagents(model)
        sx += a.vel[1]
        sy += a.vel[2]
        tot += sqrt(a.vel[1]^2 + a.vel[2]^2)
    end
    return sqrt(sx^2 + sy^2) / tot
end

"邻域内平均同类邻居数（用于说明秩序也改变了相互作用结构）"
function mean_neighbours(model)
    n = 0
    for a in allagents(model)
        n += count(b -> euclidean_distance(a.pos, b.pos, model) ≤ model.R, allagents(model)) - 1
    end
    return n / nagents(model)
end

function initialize(; R=RR, rsep=RSEP, wc=WC, wa=WA, ws=WS, vmax=3.0, vmin=1.0,
        noise=0.0, nb::Integer=NB, seed::Integer=SEED)
    space = ContinuousSpace(BOX; periodic=true)
    props = Dict(:R => R, :rsep => rsep, :wc => wc, :wa => wa, :ws => ws,
        :vmax => vmax, :vmin => vmin, :noise => noise)
    model = StandardABM(Bird, space; agent_step! = boid_step!, properties=props,
        rng=Xoshiro(seed), container=Vector)
    rng = abmrng(model)
    for _ in 1:nb
        th = rand(rng) * 2π
        sp = 0.5 * (vmax + vmin)
        add_agent!(model; vel=SVector(sp * cos(th), sp * sin(th)))
    end
    return model
end

"把一个模型画成速度场：位置为点、速度为箭头（Agents.jl v7 的 abmplot! 不支持方向场，故自绘）"
function birdpanel!(ax, model)
    ag = collect(allagents(model))
    arrows2d!(ax, [a.pos[1] for a in ag], [a.pos[2] for a in ag],
        [a.vel[1] for a in ag], [a.vel[2] for a in ag];
        normalize=true, lengthscale=6, shaftwidth=0.55, tiplength=3.0, tipwidth=2.2, color=:navy)
    scatter!(ax, [a.pos[1] for a in ag], [a.pos[2] for a in ag]; markersize=3, color=:navy)
    return
end

function main()
    book_theme!()
    println("── 鸟群（Agents.jl ContinuousSpace，$(NB) 只，周期边界 $(BOX[1])×$(BOX[2])，dt=$(DT)）──")
    println("三力权重：凝聚 wc=$(WC)，对齐 wa=$(WA)，分离 ws=$(WS)；感知半径 R=$(RR)，分离半径 $(RSEP)")
    curves = Dict{String, Vector{Float64}}()
    for (nm, kw) in (("full", NamedTuple()), ("align only", (wc=0.0, ws=0.0)),
        ("no separation", (ws=0.0,)), ("no alignment", (wa=0.0,)),
        ("no cohesion", (wc=0.0,)))
        m = initialize(; kw...)
        p0 = polarization(m)
        _, mdf = run!(m, STEPS; mdata=[polarization])
        curves[nm] = mdf.polarization
        @printf "  %-16s P: 初值 %.3f → 第50拍 %.3f → 第100拍 %.3f → 终值 %.3f\n" nm p0 mdf.polarization[51] mdf.polarization[101] mdf.polarization[end]
    end
    println("── 噪声扫描（其余参数同上，各 3 个种子取均值）──")
    noises = Float64[]
    poss = Float64[]
    for η in (0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.6, 0.9, 1.5, 3.0)
        ps = Float64[]
        for rep in 1:3
            mm = initialize(noise=η, seed=SEED + 13rep)
            run!(mm, STEPS; mdata=[polarization])
            push!(ps, polarization(mm))
        end
        push!(noises, η)
        push!(poss, mean(ps))
        @printf "  η=%.2f → P = %.3f（三个种子 %.3f / %.3f / %.3f）\n" η mean(ps) ps[1] ps[2] ps[3]
    end
    m0 = initialize()
    @printf "  初值：邻域内平均邻居数 = %.2f（稀薄气体预期 N*pi*R^2/面积 = %.2f）\n" mean_neighbours(m0) NB * π * RR^2 / (BOX[1] * BOX[2])
    run!(m0, STEPS; mdata=[polarization, mean_neighbours])
    @printf "  终态：P = %.3f，邻域内平均邻居数 = %.2f\n" polarization(m0) mean_neighbours(m0)

    m1 = initialize()
    fig = Figure(size=FIGSIZE)
    ax1 = Axis(fig[1:2, 1]; title="t = 0", aspect=AxisAspect(1), xlabel="x", ylabel="y")
    xlims!(ax1, 0, BOX[1])
    ylims!(ax1, 0, BOX[2])
    birdpanel!(ax1, m1)
    ax2 = Axis(fig[1:2, 2]; title="t = $(STEPS)", aspect=AxisAspect(1), xlabel="x", ylabel="y")
    xlims!(ax2, 0, BOX[1])
    ylims!(ax2, 0, BOX[2])
    run!(m1, STEPS; mdata=[polarization])
    birdpanel!(ax2, m1)
    ax3 = Axis(fig[1, 3]; title="polarization vs time", xlabel="step", ylabel=L"P")
    for nm in ("full", "align only", "no alignment")   # 只画决定性的三条，其余数值见打印
        c = curves[nm]
        lines!(ax3, eachindex(c) .- 1, c; label=nm, linewidth=1.3)
    end
    axislegend(ax3; position=:lt, labelsize=8, patchcolor=(colorant"#ffffff", 0.9))
    ylims!(ax3, 0, 1.55)
    ax4 = Axis(fig[2, 3]; title="noise scan", xlabel=L"\eta", ylabel=L"P")
    lines!(ax4, noises, poss; linewidth=1.4)
    scatter!(ax4, noises, poss; markersize=7, color=:black)
    ylims!(ax4, 0, 1.02)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    println("提示：三条力里真正产生秩序的是「对齐」；关掉对齐后凝聚与分离只会把群体挤成一团而不产生统一方向")
    return nothing
end

main()
