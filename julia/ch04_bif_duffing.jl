# 受迫 Duffing 振子的幅频响应：γ 先升后扫，记录稳态振幅 r
# 运行（仓库根目录）：julia --project julia/ch04_bif_duffing.jl
# 输出：images/bif-duffing.svg
#
# python 侧对每个 γ 求 solve_ivp 后取 t=(4π/ω)/2 处的状态；此处用 200 步
# 细步长 RK4 积分到同一时刻，保持双稳态跳跃的迟滞形状。

using CairoMakie
using Dynamics

const ALPHA, BETA, OMEGA, K = 1.0, -1.0, 1.25, 0.3
const N_STEPS, STEP = 4002, 1e-4
const GAMMA_MAX = N_STEPS * STEP
const T_SAMPLE = 2π / OMEGA
const N_SUB, DT = 200, (2π / OMEGA) / 200
const PARAMS = (alpha=ALPHA, beta=BETA, omega=OMEGA, gamma=0.0, k=K)

"""从 z0 出发积分到 t=T_SAMPLE，返回末态与该时刻的振幅 r。"""
function sample_radius(gamma, z0)
    p = merge(PARAMS, (gamma=gamma,))
    u = Float64.(z0)
    t = 0.0
    for _ in 1:N_SUB
        k1 = duffing(u, p, t)
        k2 = duffing(u .+ (DT / 2) .* k1, p, t + DT / 2)
        k3 = duffing(u .+ (DT / 2) .* k2, p, t + DT / 2)
        k4 = duffing(u .+ DT .* k3, p, t + DT)
        u = u .+ (DT / 6) .* (k1 .+ 2k2 .+ 2k3 .+ k4)
        t += DT
    end
    return u, hypot(u[1], u[2])
end

function create_duffing_bif_plot()
    z = [1.0, 0.0]
    rs_up = Float64[]
    rs_down = Float64[]

    # γ: 0 → γ_max
    for n in 0:(N_STEPS - 1)
        z, r = sample_radius(STEP * n, z)
        push!(rs_up, r)
    end
    # γ: γ_max → 0
    for n in 0:(N_STEPS - 1)
        z, r = sample_radius(GAMMA_MAX - STEP * n, z)
        push!(rs_down, r)
    end

    fig = Figure(size=(820, 460))
    ax = Axis(fig[1, 1]; xlabel="γ", ylabel="r")
    scatter!(ax, 0:(N_STEPS - 1), rs_up; markersize=2, color=:red, label="ramp up")
    scatter!(ax, 0:(N_STEPS - 1), rs_down; markersize=2, color=:blue, label="ramp down")
    ax.xticks = (collect(0:1000:4000), ["0.0", "0.1", "0.2", "0.3", "0.4"])
    axislegend(ax; position=:rt)

    return fig
end

function main()
    book_theme!()
    fig = create_duffing_bif_plot()
    return fig, Dynamics.save(fig, "bif-duffing")
end

main()
