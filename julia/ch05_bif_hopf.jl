# Hopf 分岔：μ 变号时稳定焦点转为极限环
# 原脚本为动画，此处取 5 个代表性 μ 的静态快照
# 临界 μ 由 BifurcationKit 的平衡点延拓 + Hopf 事件检测自动定位，
# 不再手写 μ_c=0（ds=0.01 时检测精度约 5e-4，足够快照取样）。
# 运行（仓库根目录）：julia --project julia/ch05_bif_hopf.jl
# 输出：images/bif-hopf.svg

using CairoMakie
using Dynamics
using BifurcationKit
import BifurcationKit as BK

function find_hopf_parameter()
    F(u, p) = hopf(u, p, 0.0)
    prob = BK.BifurcationProblem(F, [0.0, 0.0], (mu=-1.0,), BK.PropertyLens{:mu}())
    opt = BK.ContinuationPar(p_min=-1.0, p_max=1.0, ds=0.01,
                             max_steps=500, detect_bifurcation=3)
    br = BK.continuation(prob, BK.PALC(), opt; verbosity=0)
    idx = findfirst(sp -> sp.type == :hopf, br.specialpoint)
    return idx === nothing ? 0.0 : br.specialpoint[idx].param
end

const MU_C = find_hopf_parameter()
const MUS = MU_C .+ (-0.8, -0.4, 0.0, 0.4, 0.8)

function create_hopf_plot()
    fig = Figure(size=(1000, 380))
    axs = [Axis(fig[1, i]; title="μ = $mu", xlabel="x", ylabel="y")
           for (i, mu) in enumerate(MUS)]

    for (ax, mu) in zip(axs, MUS)
        traj, _ = solve_traj(hopf, [1.0, 0.0], (mu=mu,), (0.0, 200.0), 4000)
        lines!(ax, traj[1, :], traj[2, :]; color=:blue, linewidth=0.6)
    end

    return fig, axs
end

function main()
    book_theme!()
    fig, _ = create_hopf_plot()
    return fig, Dynamics.save(fig, "bif-hopf")
end

main()
