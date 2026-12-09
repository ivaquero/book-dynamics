# 第 12 章：Mackey–Glass 在 (n, τ) 平面上的振荡/收敛分区
# 运行（仓库根目录）：julia --project julia/ch12_eq_mckey_.jl
# 输出：images/mckey-stability.svg
# 注意：计数循环逐字复刻 python 侧 ch12_eq_mckey_.py（包括 X_tau 的手工索引）。

using CairoMakie
using Dynamics

function main()
    book_theme!()
    n_list = collect(range(0.0, 0.5; step=0.01))[1:50]
    τ_list = collect(range(0.0, 0.5; step=0.01))[1:50]
    h = 0.01
    period = 1000
    matrix = zeros(Int, length(n_list), length(τ_list))

    for (i, n) in enumerate(n_list), (j, τ) in enumerate(τ_list)
        x_arr = euler_delay(mckey_glass, 2.0, (n=n, L=6.0, Vmax=16.0), h, period, τ;
                            history_value=0.5)
        count = 0
        currency_sign = -1
        delay_steps = round(Int, τ / h)
        for ii in 0:(period - 1)
            X_tau = (ii * h <= τ || ii - delay_steps < 0) ? 0.5 : x_arr[ii - delay_steps + 1]
            val = mckey_glass(x_arr[ii + 1], X_tau, n)
            s = sign(val)
            if s != currency_sign
                count += 1
                currency_sign = -currency_sign
            end
        end
        matrix[i, j] = count > 3 ? 1 : 0
    end

    fig = Figure(size=(480, 420))
    ax = Axis(fig[1, 1]; xlabel="τ", ylabel="n", limits=(0, 0.5, 0, 0.5))
    heatmap!(ax, τ_list, n_list, matrix; colormap=cgrad([:white, :black]))
    fig, Dynamics.save(fig, "mckey-stability")
end

main()
