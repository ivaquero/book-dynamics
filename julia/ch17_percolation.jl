# 第 17 章「渗流」一节配图：同一张多孔介质在四个填充率下的湿化结果。
# 湿化过程用 CellularAutomata.jl 的 Life 规则实现——出生集 {1,…,4}、存活集 {0,…,4}、
# von Neumann(1) 邻域，即"有活邻居就活、活了就恒活"的膨胀（dilation），再用多孔掩膜
# 逐拍取交；取 von Neumann 而非 Moore 邻域是为了让湿化簇与 4 连通（最近邻）的
# 标准格点渗流一致——脚本内用 BFS 独立复算并逐一核对两者给出同一个簇。
# 同时扫描 L=64/128 的左右穿越概率定出实测 p_c，并对临界大簇做盒计数。
# 运行（仓库根目录）：julia --project=julia/Dynamics julia/ch17_percolation.jl
# 输出：images/ca-percolation.svg

using CairoMakie
using CellularAutomata
using Dynamics
using Random
using Printf
using Base64

const SEED = 20261212
const L = 48                     # 成图用的格阵边长
const PS = (0.40, 0.55, 0.592746, 0.70)
const FIGSIZE = (760, 210)
const PX = 3
const NAME = "ca-percolation"
const PC_EXACT = 0.592746        # 方格点 4 连通 site 渗流的数值公认阈值（未严格证明）

# 膨胀规则（4 邻域）：死格有 ≥1 个活邻居即活；活格恒活（存活集含 0，孤立活格也不灭）
const DILATE = Life(((1, 2, 3, 4), (0, 1, 2, 3, 4)); neighborhood=VonNeumann(1))

"随机多孔介质：每格以概率 p 打通"
function porous(p::Real, n::Integer, rng)
    return [rand(rng) < p ? 1 : 0 for _ in 1:n, _ in 1:n]
end

"""
从最左列开始湿化：每拍先由 CellularAutomata.jl 推进一步膨胀，再与多孔介质取交
（非多孔格永不湿）。返回 (湿格掩膜, 收敛拍数, 是否左右贯通)。
"""
function wetify(porous::AbstractMatrix{Int}; maxsteps=20_000)
    n, m = size(porous)
    wet = zeros(Int, n, m)
    for i in 1:n
        porous[i, 1] == 1 && (wet[i, 1] = 1)
    end
    steps = 0
    while true
        grown = next_state(DILATE, wet; boundary=ConstantBoundary(0))
        nxt = [grown[i, j] == 1 && porous[i, j] == 1 ? 1 : 0 for i in 1:n, j in 1:m]
        steps += 1
        nxt == wet && break
        wet = nxt
        steps ≥ maxsteps && break
    end
    crosses = any(wet[i, m] == 1 for i in 1:n)
    return wet, steps, crosses
end

"独立算法（4 邻域 BFS）复算与左列相连的开格集合，用于校验 CA 湿化"
function bfs_cluster(porous::AbstractMatrix{Int})
    n, m = size(porous)
    seen = falses(n, m)
    stack = Int[]
    for i in 1:n
        porous[i, 1] == 1 && !seen[i, 1] && (seen[i, 1] = true; push!(stack, i))
    end
    while !isempty(stack)
        k = pop!(stack)
        i, j = (k - 1) % n + 1, (k - 1) ÷ m + 1
        for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            ii, jj = i + di, j + dj
            (1 ≤ ii ≤ n && 1 ≤ jj ≤ m) || continue
            (seen[ii, jj] || porous[ii, jj] != 1) && continue
            seen[ii, jj] = true
            push!(stack, ii + (jj - 1) * n)
        end
    end
    return seen
end

function panel!(fig, col, p, porous, wet; title)
    state = [porous[i, j] == 0 ? 0 : (wet[i, j] == 1 ? 2 : 1) for i in axes(porous, 1), j in axes(porous, 2)]
    ax = Axis(fig[1, col]; aspect=DataAspect(), title=title,
        xgridvisible=false, ygridvisible=false,
        xticklabelsvisible=false, yticklabelsvisible=false,
        xticksvisible=false, yticksvisible=false, xticksize=0, yticksize=0,
        leftspinevisible=true, rightspinevisible=false,
        topspinevisible=true, bottomspinevisible=true, spinewidth=0.6,
        titlesize=11)
    image!(ax, (0, size(porous, 2)), (0, size(porous, 1)), Float64.(state);
        colormap=[RGBf(0.88, 0.88, 0.88), RGBf(0.99, 0.99, 0.99), RGBf(0.12, 0.20, 0.45)],
        colorrange=(0, 2), interpolate=false)
    return ax
end

"像素图直接存 SVG 会把每格画成矩形，故先渲染 PNG，再包一层 base64 的 SVG 外壳。"
function embed_png_as_svg!(fig; w=FIGSIZE[1] * PX, h=FIGSIZE[2] * PX)
    png_path = joinpath(tempdir(), "dynam_percolation_$(getpid()).png")
    CairoMakie.save(png_path, fig; px_per_unit=PX)
    b64 = base64encode(read(png_path))
    rm(png_path; force=true)
    svg = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="$w" height="$h" viewBox="0 0 $w $h">
<image width="$w" height="$h" href="data:image/png;base64,$b64"/>
</svg>
"""
    path = Dynamics.figure_path("ca-percolation"; fmt="svg")
    open(path, "w") do io
        write(io, svg)
    end
    return path
end

function main()
    book_theme!()
    rng = MersenneTwister(SEED)
    fig = Figure(size=FIGSIZE)
    for (k, p) in enumerate(PS)
        por = porous(p, L, rng)
        wet, steps, crosses = wetify(por)
        seen = bfs_cluster(por)
        agree = all(wet .== Int.(seen))
        nf = count(==(1), wet)
        @printf "成图 L=%d  p=%.6f：湿化收敛于 %3d 拍，湿格 %5d/%d = %.4f，左右贯通 = %-5s（与 BFS 逐一相符 = %s）\n" L p steps nf (L*L) nf/(L*L) crosses agree
        panel!(fig, k, p, por, wet; title="p = $(round(p; digits=3))")
    end
    out = embed_png_as_svg!(fig)
    println("图已保存：", out)

    # ── 正文用的阈值扫描（BFS 判贯通，样本 400）──
    println("\n── 穿越概率与 p_c（L 递增，每点 400 个样本）──")
    for n in (64, 128)
        rng2 = MersenneTwister(SEED + 5)
        ps = range(0.46, 0.74; length = 15)
        probs = Float64[]
        for p in ps
            c = 0
            for _ in 1:400
                por = porous(p, n, rng2)
                seen = bfs_cluster(por)
                c += any(seen[i, n] for i in 1:n)
            end
            push!(probs, c / 400)
        end
        idx = findfirst(q -> q ≥ 0.5, probs)
        pc = ps[idx]
        if idx > 1
            p0, p1, q0, q1 = ps[idx-1], ps[idx], probs[idx-1], probs[idx]
            pc = p0 + (0.5 - q0) / (q1 - q0) * (p1 - p0)
        end
        @printf "  L=%-4d 实测 P_cross=0.5 处 p_c = %.4f（严格值 %.6f）\n" n pc PC_EXACT
        println("       p 值：", round.(ps; digits=3))
        println("       P_cross：", round.(probs; digits=3))
    end

    println("\n── 临界大簇的盒维数（L=256，p=p_c）──")
    rng3 = MersenneTwister(SEED + 7)
    por = porous(PC_EXACT, 256, rng3)
    seen = bfs_cluster(por)
    wmask = Int.(seen)
    ls = [2, 4, 8, 16, 32, 64]
    nb = [boxcount(wmask, l) for l in ls]
    @printf "  ℓ = %s\n  N = %s\n" join(ls, ", ") join(nb, ", ")
    for k in axes(ls, 1)[2:end]
        @printf "  ℓ∈[%2d,%2d] 局部斜率 = %.3f\n" ls[k-1] ls[k] log(nb[k-1]/nb[k]) / log(ls[k]/ls[k-1])
    end
    x = log.(1 ./ ls); y = log.(nb)
    mx, my = sum(x)/length(x), sum(y)/length(y)
    s = sum((x .- mx) .* (y .- my)) / sum((x .- mx) .^ 2)
    @printf "  全段拟合 d_f = %.3f（理论 91/48 = %.4f）；簇含 %d 格，占全阵 %.4f\n" s 91/48 count(==(1), wmask) count(==(1), wmask)/(256*256)

    println("\n── 湿化拍数随 p 的变化（L=128，临界慢化）──")
    rng4 = MersenneTwister(SEED + 3)
    for p in (0.45, 0.50, 0.55, PC_EXACT, 0.65, 0.75)
        por2 = porous(p, 128, rng4)
        w2, st, cr = wetify(por2)
        @printf "  p=%.6f：收敛 %4d 拍，湿格占比 %.4f，贯通 %s\n" p st count(==(1), w2)/(128*128) cr
    end
    return nothing
end

"边长 l 的盒子中，至少碰到一个湿格者计数"
function boxcount(mask::AbstractMatrix{Int}, l::Integer)
    n, m = size(mask)
    nb = 0
    for i0 in 1:l:n
        for j0 in 1:l:m
            hit = false
            for i in i0:min(i0 + l - 1, n)
                for j in j0:min(j0 + l - 1, m)
                    if mask[i, j] == 1
                        hit = true
                        break
                    end
                end
                hit && break
            end
            hit && (nb += 1)
        end
    end
    return nb
end

"邻域换成 Moore(1)（含对角，即 8 连通）时的湿化簇大小，用于说明「邻域即模型」"
function moore_contrast(n::Int, p::Float64, seed::Int)
    D8 = Life(((1, 2, 3, 4, 5, 6, 7, 8), (0, 1, 2, 3, 4, 5, 6, 7, 8)))
    rng = MersenneTwister(seed)
    por = [rand(rng) < p ? 1 : 0 for _ in 1:n, _ in 1:n]
    wet = zeros(Int, n, n)
    for i in 1:n
        por[i, 1] == 1 && (wet[i, 1] = 1)
    end
    while true
        grown = next_state(D8, wet; boundary=ConstantBoundary(0))
        nxt = [grown[i, j] == 1 && por[i, j] == 1 ? 1 : 0 for i in 1:n, j in 1:n]
        nxt == wet && break
        wet = nxt
    end
    return count(==(1), por), count(==(1), wet), count(==(1), bfs_cluster(por))
end

function main2()
    println("\n── 邻域对照（L=24，p=0.40，种子 2；同一片多孔介质）──")
    nop, w8, w4 = moore_contrast(24, 0.40, 2)
    @printf "  开格 %d：4 连通（von Neumann 邻域）湿化簇 = %d，8 连通（Moore 邻域）湿化簇 = %d\n" nop w4 w8
    println("  → 只改邻域、不改状态数与规则结构，连通性判据就换了一个模型（阈值亦随之改变）")
    return nothing
end

main()
main2()
