# Feigenbaum 分岔图：对 μ 扫描 Logistic 映射的 attractor 点
# 运行（仓库根目录）：julia --project julia/ch10/ch10_feigenbaum.jl
# 输出：images/feigenbaum.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    rs = range(0.0, 4.0; length=2000)
    xs = Float64[]
    ys = Float64[]
    for r in rs
        x = 0.1
        for _ in 1:500
            x = logistic_map(x, r)
        end
        for _ in 1:50
            x = logistic_map(x, r)
            push!(xs, r)
            push!(ys, x)
        end
    end

    fig = Figure(size=(680, 460))
    ax = Axis(fig[1, 1]; xlabel="μ", ylabel="x")
    # SVG 散点抽样：每 10 点取 1 点，保持分岔结构同时控制文件体积
    idx = firstindex(xs):10:lastindex(xs)
    scatter!(ax, xs[idx], ys[idx]; color=:red, markersize=1.0)
    return fig, Dynamics.save(fig, "feigenbaum")
end

main()
