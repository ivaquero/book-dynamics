# 四维哈密顿系统的三维轨道投影 (p1, q1, q2)
# 运行（仓库根目录）：julia --project julia/ch04/ch04_hamiltonian2.jl
# 输出：images/hamiltonian2.png

using CairoMakie
using Dynamics

const P = (w1=sqrt(2.0), w2=1.0)
const Z0 = [0.5, 1.5, 0.5, 0.0]

function create_hamiltonian2_plot()
    traj, _ = solve_traj(hamiltonian_4d, Z0, P, (0.0, 100.0), 10001)
    idx = 1:5:10001

    fig = Figure(size=(700, 560))
    ax = Axis3(fig[1, 1]; xlabel="p₁", ylabel="q₁", zlabel="q₂",
               title="H=1.365416000")
    lines!(ax, traj[1, idx], traj[3, idx], traj[4, idx]; color=:blue, linewidth=0.5)

    return fig
end

function main()
    book_theme!()
    fig = create_hamiltonian2_plot()
    return fig, Dynamics.save(fig, "hamiltonian2")
end

main()
