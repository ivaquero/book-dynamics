# Hénon 映射吸引子散点图
# 运行（仓库根目录）：julia --project julia/ch10/ch10_map_henon.jl
# 输出：images/henon-map.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    a, b = 1.2, 0.4
    x0 = ((1 - b) / 2, (1 - b) / 2)
    _, _ = iterate_map_2d(henon, x0, 100, (a=a, b=b))  # warmup，丢弃（与 python 一致）
    X, Y = iterate_map_2d(henon, x0, 10000, (a=a, b=b))

    fig = Figure(size=(620, 480))
    ax = Axis(fig[1, 1]; xlabel="x", ylabel="y")
    idx = firstindex(X):3:lastindex(X)
    scatter!(ax, X[idx], Y[idx]; color=:blue, markersize=1)
    return fig, Dynamics.save(fig, "henon-map")
end

main()
