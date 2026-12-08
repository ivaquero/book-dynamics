# Logistic 映射的吸引子点与 Lyapunov 指数对照
# 运行（仓库根目录）：julia --project julia/ch10_ind_lyapunov.jl
# 输出：images/logistic-lyapunov.svg

using CairoMakie
using Dynamics

function main()
    book_theme!()
    n_points = 16000
    step = 20.0 / n_points
    μs = [3.0 + step * i for i in 0:(round(Int, 20 / step) - 1)]
    λs = Float64[]
    attractor = Float64[]
    for r in μs
        x = 0.1
        acc = 0.0
        for _ in 1:100
            x = logistic_map(x, r)
            acc += log(abs(r - 2 * r * x))
        end
        push!(λs, acc / 100)
        for _ in 1:20
            x = logistic_map(x, r)
            push!(attractor, x)
        end
    end

    fig = Figure(size=(760, 480))
    ax = Axis(fig[1, 1]; xlabel="μ", ylabel="", limits=(nothing, (-1, 1)),
              title="Logistic map versus Lyapunov exponent")
    xs = range(3.0, 4.0; length=length(attractor))
    idx = 1:4:length(xs)
    lines!(ax, xs[idx], zeros(length(idx)); color=:black)
    scatter!(ax, xs[idx], attractor[idx]; color=:red, markersize=3, label="Logistic map")
    lines!(ax, μs, λs; color=:blue, linewidth=1, label="Lyapunov exponent")
    axislegend(ax; position=:rt)
    return fig, Dynamics.save(fig, "logistic-lyapunov")
end

main()
