# 第 17 章「Ising 模型」配图：Wolff 簇算法。
# 忠实复刻 book-probability/python/physics.py 的 physics/ising：
# 3×3 格点、T=2.0、同向键以 1−exp(−2/T) 成簇、1000 步、seed=1337，
# 横轴蒙特卡洛步、纵轴总磁化强度的蓝色散点。
# 与 ch17_ising.jl 互补：那支脚本用 Metropolis 单自旋翻转扫温度求临界指数，
# 本脚本只画 Wolff 簇更新单温度下的磁化强度涨落。
# 运行（仓库根目录）：julia --project julia/ch17/ch17_ising_wolff.jl
# 输出：images/ising-wolff.png

using CairoMakie
using Dynamics

const NAME = "ising-wolff"

function main()
    book_theme!()
    steps = 1000
    history = ising_wolff_history(; grid_size=3, temperature=2.0,
        num_steps=steps, seed=1337)

    fig = Figure(size=(800, 400))
    ax = Axis(fig[1, 1]; xlabel="Monte Carlo Steps", ylabel="Magnetization",
        title="Wolff Algorithm - 3x3 Ising Model at T=2.0")
    scatter!(ax, 1:steps, history; color=:blue, markersize=3)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
