# 第 12 章：Mackey–Glass 方程随 Hill 指数 n 的失稳（动画改静态快照）
# 运行（仓库根目录）：julia --project julia/ch12/ch12_mckey.jl
# 输出：images/mckey-glass-n.png

using CairoMakie
using Dynamics

function main()
    book_theme!()
    ts = collect(range(0.0, 10.0; length=1000))
    p_base = (L=6.0, Vmax=16.0)

    fig = Figure(size=(760, 620))
    for (i, n) in enumerate(1:9)
        row, col = divrem(i - 1, 3)
        ax = Axis(fig[row + 1, col + 1]; xlabel="time", ylabel="X",
                  title="n = $n", limits=(0, 10, 0, 4))
        x = euler_delay(mckey_glass, 2.0, merge(p_base, (n=Float64(n),)), 0.01,
                        length(ts), 0.2; history_value=0.5)
        lines!(ax, ts, x; color=:black, linewidth=0.9)
    end

    fig, Dynamics.save(fig, "mckey-glass-n")
end

main()
