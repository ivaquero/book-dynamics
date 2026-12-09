# 第 14 章：OGY 参数微扰控制 Logistic 映射（等待捕获）
# 运行（仓库根目录）：julia --project julia/ch14_ogy_logistic.jl
# 输出：images/ogy-logistic.svg

using CairoMakie
using Printf
using Dynamics

const R_NOMINAL = 3.8
const X_FIXED = 1 - 1 / R_NOMINAL
const LAMBDA_U = R_NOMINAL * (1 - 2 * X_FIXED)
const B_LIN = X_FIXED * (1 - X_FIXED)
const N_FREE = 150
const N_CTRL = 500
const DR_MAX = 0.05
# python 侧 rng = np.random.default_rng(42); rng.uniform(0.3, 0.7)
const X0 = 0.6095824194223853

function run(x0, n_free, n_ctrl, dr_max)
    n_total = n_free + n_ctrl
    x = zeros(n_total)
    dr = zeros(n_total)
    captured = nothing
    x[1] = x0
    for n in 2:n_total
        if n > n_free
            ideal = -LAMBDA_U * (x[n - 1] - X_FIXED) / B_LIN
            if abs(ideal) <= dr_max
                dr[n] = ideal
                captured === nothing && (captured = n)
            end
        end
        x[n] = logistic_map(x[n - 1], R_NOMINAL + dr[n])
    end
    return x, dr, captured
end

function main()
    book_theme!()
    x, dr, captured = run(X0, N_FREE, N_CTRL, DR_MAX)
    # Julia 的 1-based 步号比 python 的 0-based 大 1，正文沿用 python 的编号。
    reported = captured === nothing ? "-" : string(captured - 1)
    @printf("不动点 x_F = %.4f, lambda_u = %.3f, 第 %s 步捕获\n",
            X_FIXED, LAMBDA_U, reported)

    fig = Figure(size=(620, 400))
    ax_x = Axis(fig[1, 1]; ylabel="x_n", limits=(nothing, nothing, 0, 1.05))
    lines!(ax_x, x; color=:black, linewidth=0.9)
    hlines!(ax_x, X_FIXED; color="#d7301f", linestyle=:dash, linewidth=1.0, label="x_F")
    vlines!(ax_x, N_FREE; color="#1f77b4", linestyle=:dot, linewidth=1.2)
    text!(ax_x, N_FREE + 8, 0.98; text="control on", color="#1f77b4", fontsize=8,
          align=(:left, :top))
    axislegend(ax_x; position=:rb)

    ax_p = Axis(fig[2, 1]; xlabel="n", ylabel="δr", limits=(nothing, nothing, -1.15 * DR_MAX, 1.15 * DR_MAX))
    lines!(ax_p, dr; color="#1f77b4", linewidth=1.0)
    hlines!(ax_p, DR_MAX; color=:gray, linestyle=:dash, linewidth=0.8)
    hlines!(ax_p, -DR_MAX; color=:gray, linestyle=:dash, linewidth=0.8)
    vlines!(ax_p, N_FREE; color="#1f77b4", linestyle=:dot, linewidth=1.2)

    fig, Dynamics.save(fig, "ogy-logistic")
end

main()
