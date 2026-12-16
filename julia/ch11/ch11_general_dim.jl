# 第 11 章「多重分形」配图：二项测度的 τ(q)、D_q 与 f(α) 三条曲线。
# 忠实复刻 book-probability/python/fractals.py 的 fractals/general_dim：
# p1=1/9、p2=8/9、k=500、q∈[-20,20]、τ 取 1000 点、D_q 两段各 100 点。
#
# 符号约定警告：本脚本沿用原书的 τ 取正号、以 3 为底对数；本书第 11 章正文用
# τ 取负号、以 2 为底（τ(0) = −D_0 = −1），两套数值不可直接比较。正文的多重
# 分形三谱以 ch11_multifractal.jl 与书中数值表为准，本图仅作另一套约定的独立
# 实现对照。
#
# 运行（仓库根目录）：julia --project julia/ch11/ch11_general_dim.jl
# 输出：images/general-dim.png

using CairoMakie
using Dynamics
using Printf

const NAME = "general-dim"

function main()
    book_theme!()
    c = general_dim_curves(; p1=1 / 9, p2=8 / 9, k=500,
        x_min=-20.0, x_max=20.0, tau_num=1000, dq_num=100)

    fig = Figure(size=(620, 720))
    ax1 = Axis(fig[1, 1]; xlabel=L"q", ylabel=L"τ(q)")
    lines!(ax1, c.xq, c.tau)
    ax2 = Axis(fig[2, 1]; xlabel="q", ylabel=L"D_q")
    lines!(ax2, c.x1, c.dq1)
    lines!(ax2, c.x2, c.dq2)
    ax3 = Axis(fig[3, 1]; xlabel=L"α", ylabel=L"f(α)")
    lines!(ax3, c.xa, c.f)

    @printf "τ(−20)=%.4f τ(20)=%.4f；D_q(−20)=%.4f D_q(20)=%.4f\n" c.tau[1] c.tau[end] c.dq1[1] c.dq2[end]
    @printf "f(α) 峰高=%.4f，α 跨度=[%.4f, %.4f]\n" maximum(c.f) minimum(c.xa) maximum(c.xa)

    out = Dynamics.save(fig, NAME)
    println("图已保存：", out)
    return nothing
end

main()
