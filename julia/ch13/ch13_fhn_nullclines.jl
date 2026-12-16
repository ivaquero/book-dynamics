# 第 13 章：FHN 零倾斜线 V(1−V)(V−θ) 与 γV
# 运行（仓库根目录）：julia --project julia/ch13/ch13_fhn_nullclines.jl
# 输出：images/fhn-nullclines.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    V = collect(-2.0:0.01:2.04)
    W, w = fhn_nullclines(V; theta=0.1, gamma_slope=2.0)

    fig = Figure(size=(520, 340))
    ax = Axis(fig[1, 1]; xlabel="V", ylabel="w", limits=(-2, 2.05, nothing, nothing))
    lines!(ax, V, W)
    lines!(ax, V, w)
    fig, Dynamics.save(fig, "fhn-nullclines")
end

main()
